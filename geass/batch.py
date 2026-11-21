"""Stream CSV molecule inputs to structured Geass JSONL results."""

import csv
import json
import threading
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path

from rdkit import Chem
from tqdm.auto import tqdm

from .results import FragmentationResult


MAX_WORKERS = 8
BATCH_SIZE = 256

def fragment_csv(engine, csv_path, output, smiles_column="smiles", id_column="molecule_id"):
    """Process CSV rows concurrently without loading all molecules into memory."""
    csv_path = Path(csv_path)
    output = Path(output)
    if output.suffix.lower() != ".jsonl":
        raise ValueError("Batch output must be a .jsonl file")

    with csv_path.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or smiles_column not in reader.fieldnames:
            raise ValueError(f"CSV requires a '{smiles_column}' column")
        has_ids = id_column in reader.fieldnames
        total = sum(1 for _ in reader)
        source.seek(0)
        reader = csv.DictReader(source)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", encoding="utf-8") as results_stream:
            seen_ids = set()

            def records():
                for row_number, row in enumerate(reader, start=1):
                    molecule_id = (row[id_column] or "").strip() if has_ids else ""
                    molecule_id = molecule_id or f"row_{row_number:06d}"
                    if molecule_id in seen_ids:
                        raise ValueError(f"Duplicate molecule_id: {molecule_id}")
                    seen_ids.add(molecule_id)
                    yield molecule_id, (row.get(smiles_column) or "").strip()

            record_iterator = records()
            worker_state = threading.local()

            def process_record(record):
                molecule_id, smiles = record
                try:
                    worker_engine = getattr(worker_state, "engine", None)
                    if worker_engine is None:
                        worker_engine = type(engine)(
                            annotate=engine.annotate,
                            sim_threshold=engine.sim_threshold,
                            verbose=engine.verbose,
                            as_dict=engine.as_dict,
                        )
                        worker_state.engine = worker_engine
                    mol = Chem.MolFromSmiles(smiles) if smiles else None
                    if mol is None:
                        raise ValueError(f"Invalid input SMILES: {smiles!r}")
                    return worker_engine.fragment_mol(
                        mol, molecule_id=molecule_id)
                except Exception:
                    return FragmentationResult(
                        molecule_id=molecule_id,
                        input_smiles=smiles,
                        status="error",
                    )

            with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
                progress = tqdm(total=total, unit="molecule", desc="Fragmenting CSV")
                try:
                    while True:
                        batch = list(islice(record_iterator, BATCH_SIZE))
                        if not batch:
                            break
                        for result in executor.map(process_record, batch):
                            results_stream.write(
                                json.dumps(result.to_dict(), ensure_ascii=False) + "\n"
                            )
                            progress.update(1)
                finally:
                    progress.close()
    return output
