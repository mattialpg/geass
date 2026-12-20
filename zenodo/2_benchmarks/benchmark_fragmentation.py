#!/usr/bin/env python3
"""Run the manuscript-scale Geass, BRICS and MetDis benchmark.

Run from the repository root:

    python zenodo/2_benchmarks/benchmark_fragmentation.py

Uses 10,000 filtered NP Atlas molecules, seed 2026, Geass annotation
at MAP4 threshold 0.32, and a 20-second MetDis search limit. Coverage requires
at least two fragment occurrences, including repeats. A completed benchmark
writes one JSONL file per method to data/.
"""

from __future__ import annotations

import json
import math
from multiprocessing import get_context
import sys
import time
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from rdkit import Chem
from rdkit.Chem import BRICS
from tqdm.auto import tqdm

BENCHMARK_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCHMARK_DIR.parents[1]
INPUT_PATH = REPO_ROOT / "zenodo/data/npatlas_filtered.csv"
OUTPUT_DIR = BENCHMARK_DIR / "data"
MAP4_CACHE_PATH = REPO_ROOT / "geass/resources/MRS_map4_minhash.npz"
METHODS = ("GEASS", "BRICS", "MetDis")
SAMPLE_SIZE = 10000
SEED = 2026
METADI_TIME_LIMIT_S = 20
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(BENCHMARK_DIR))


def _load_sample():
    data = pd.read_csv(INPUT_PATH, usecols=["npaid", "ISOSMILES"])
    sample = data.sample(n=SAMPLE_SIZE, random_state=SEED).reset_index(drop=True)
    sample["ROMol"] = [Chem.MolFromSmiles(s) for s in sample["ISOSMILES"]]
    return sample


def _run_once(method, worker, mol):
    start = time.perf_counter()
    try:
        if method == "GEASS":
            fragments = worker.get_fragments(Chem.Mol(mol))
        elif method == "BRICS":
            fragmented = BRICS.BreakBRICSBonds(Chem.Mol(mol))
            fragments = Chem.GetMolFrags(fragmented, asMols=True)
        fragments = list(fragments or [])
        error = "" if fragments else "no_output"
    except Exception as exc:
        fragments, error = [], f"{type(exc).__name__}: {exc}"
    return fragments, time.perf_counter() - start, error


def _metdis_worker(connection):
    from metadisassembler import MetaDisassembler

    with connection:
        connection.send(None)
        while True:
            try:
                smiles = connection.recv()
            except EOFError:
                return
            worker = MetaDisassembler()
            # The parent enforces one deadline for the entire query.
            worker.time_limit = math.inf
            start = time.perf_counter()
            try:
                if not worker.input_query(smiles):
                    raise ValueError("MetDis rejected the query SMILES")
                worker.disassemble(write_output=False)
                targets = worker.result[0]["target"] if worker.result else []
                fragments = [Chem.MolToSmiles(worker.cpds[i].mol) for i in targets]
                error = "" if fragments else "no_output"
            except Exception as exc:
                fragments, error = [], f"{type(exc).__name__}: {exc}"
            connection.send((fragments, time.perf_counter() - start, error))


class MetDisRunner:
    def __init__(self, time_limit=METADI_TIME_LIMIT_S):
        self.context = get_context("spawn")
        self.time_limit = time_limit
        self.connection = self.process = None

    def close(self):
        if self.connection is not None:
            self.connection.close()
            self.connection = None
        if self.process is not None:
            if self.process.is_alive():
                self.process.terminate()
            self.process.join()
            self.process.close()
            self.process = None

    def run(self, smiles):
        if self.process is None:
            parent, child = self.context.Pipe()
            self.connection = parent
            process = self.context.Process(target=_metdis_worker, args=(child,))
            with child:
                process.start()
            self.process = process
            if not parent.poll(60):
                raise RuntimeError("Metabolic Disassembler worker did not start")
            parent.recv()

        start = time.perf_counter()
        try:
            self.connection.send(smiles)
            remaining = max(0, self.time_limit - (time.perf_counter() - start))
            if self.connection.poll(remaining):
                fragments, runtime_s, error = self.connection.recv()
                if time.perf_counter() - start < self.time_limit:
                    return fragments, runtime_s, error
        except (EOFError, OSError) as exc:
            self.close()
            return [], time.perf_counter() - start, f"worker_error: {exc}"
        self.close()
        return [], float(self.time_limit), "timeout"


def main():
    if not MAP4_CACHE_PATH.is_file():
        raise FileNotFoundError(f"MRS MAP4 cache not found: {MAP4_CACHE_PATH}")
    from geass import Geass

    sample = _load_sample()
    output_paths = [OUTPUT_DIR / f"{method.lower()}.jsonl" for method in METHODS]
    geass_worker = Geass(annotate=True, sim_threshold=0.32)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(dir=OUTPUT_DIR) as temp_dir, closing(MetDisRunner()) as metdis:
        temp_paths = [Path(temp_dir) / path.name for path in output_paths]
        for method, temp_path in zip(METHODS, temp_paths):
            with temp_path.open("w", encoding="utf-8") as results:
                for molecule in tqdm(sample.itertuples(index=False),
                    total=len(sample), desc=method, unit="molecule"):
                    molecule_id = str(molecule.npaid)
                    if method == "MetDis":
                        fragment_smiles, runtime_s, error = metdis.run(molecule.ISOSMILES)
                    else:
                        fragments, runtime_s, error = _run_once(
                            method, geass_worker, molecule.ROMol)
                        fragment_smiles = [Chem.MolToSmiles(fragment) for fragment in fragments]
                    record = {
                        "molecule_id": molecule_id,
                        "fragment_smiles": fragment_smiles,
                        "runtime_s": runtime_s,
                        "ok": len(fragment_smiles) >= 2,
                    }
                    if error:
                        record["error"] = error
                    results.write(json.dumps(record) + "\n")
                    results.flush()
        for temp_path, output_path in zip(temp_paths, output_paths):
            temp_path.replace(output_path)
    print(f"Results saved in {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
