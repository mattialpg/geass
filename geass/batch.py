"""Stream CSV molecule inputs to structured Geass JSONL results."""

import csv
import json
from pathlib import Path

from .results import FragmentationResult


SUMMARY_COLUMNS = [
    "molecule_id", "status", "n_fragments", "n_connections",
    "n_direct", "n_similarity", "n_special", "n_unannotated", "error",
]


def fragment_csv(engine, csv_path, output, smiles_column="smiles", id_column="molecule_id"):
    """Process a CSV row by row without loading all molecular graphs into memory."""
    csv_path = Path(csv_path)
    output = Path(output)
    if output.suffix.lower() != ".jsonl":
        raise ValueError("Batch output must be a .jsonl file")
    summary = output.with_name(f"{output.stem}_summary.csv")
    if output.exists() or summary.exists():
        raise FileExistsError("Output JSONL or summary CSV already exists")

    with csv_path.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames or smiles_column not in reader.fieldnames:
            raise ValueError(f"CSV requires a '{smiles_column}' column")
        has_ids = id_column in reader.fieldnames
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("x", encoding="utf-8") as results_stream, summary.open(
            "x", encoding="utf-8", newline=""
        ) as summary_stream:
            writer = csv.DictWriter(summary_stream, fieldnames=SUMMARY_COLUMNS)
            writer.writeheader()
            seen_ids = set()
            for row_number, row in enumerate(reader, start=1):
                molecule_id = (row[id_column] or "").strip() if has_ids else ""
                molecule_id = molecule_id or f"row_{row_number:06d}"
                if molecule_id in seen_ids:
                    raise ValueError(f"Duplicate molecule_id: {molecule_id}")
                seen_ids.add(molecule_id)
                smiles = (row.get(smiles_column) or "").strip()
                try:
                    result = engine.fragment(smiles, molecule_id=molecule_id)
                except Exception as exc:
                    result = FragmentationResult(
                        molecule_id=molecule_id,
                        input_smiles=smiles,
                        standardized_smiles=None,
                        status="error",
                        error=f"{type(exc).__name__}: {exc}",
                    )

                results_stream.write(
                    json.dumps(result.to_dict(), ensure_ascii=False) + "\n"
                )
                statuses = [fragment.annotation_status for fragment in result.fragments]
                writer.writerow({
                    "molecule_id": molecule_id,
                    "status": result.status,
                    "n_fragments": len(result.fragments) if result.status != "error" else "",
                    "n_connections": len(result.connections) if result.status != "error" else "",
                    "n_direct": statuses.count("Direct") if result.status != "error" else "",
                    "n_similarity": statuses.count("Similarity") if result.status != "error" else "",
                    "n_special": statuses.count("Special") if result.status != "error" else "",
                    "n_unannotated": (statuses.count("None") + statuses.count("not_run")) if result.status != "error" else "",
                    "error": result.error or "",
                })
    return output, summary
