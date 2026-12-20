#!/usr/bin/env python3
"""Run the manuscript-scale Geass, BRICS and MetDis benchmark.

Run from the repository root:

    python zenodo/benchmarks/fragmentation_benchmark.py

Uses 10,000 filtered NP Atlas molecules, seed 2026, Geass annotation
at MAP4 threshold 0.32, and a 20-second MetDis search limit. Coverage requires
at least two fragment occurrences, including repeats. A completed benchmark
writes one JSONL file per method, replacing any previous results.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from rdkit import Chem
from rdkit.Chem import BRICS
from tqdm.auto import tqdm

BENCHMARK_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCHMARK_DIR.parents[1]
INPUT_PATH = REPO_ROOT / "zenodo/NPA_fragmentation/data/npatlas_filtered.csv"
OUTPUT_DIR = BENCHMARK_DIR / "results"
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


def _run_once(method, worker, mol, smiles):
    start = time.perf_counter()
    try:
        if method == "GEASS":
            fragments = worker.get_fragments(Chem.Mol(mol))
        elif method == "BRICS":
            fragmented = BRICS.BreakBRICSBonds(Chem.Mol(mol))
            fragments = Chem.GetMolFrags(fragmented, asMols=True)
        else:
            if not worker.input_query(smiles):
                raise ValueError("MetDis rejected the query SMILES")
            worker.disassemble(write_output=False)
            fragments = ([worker.cpds[index].mol for index in worker.result[0]["target"]]
                if worker.result else [])
        fragments = list(fragments or [])
        error = "" if fragments else "no_output"
    except Exception as exc:
        fragments, error = [], f"{type(exc).__name__}: {exc}"
    return fragments, time.perf_counter() - start, error


def main():
    if not MAP4_CACHE_PATH.is_file():
        raise FileNotFoundError(f"MRS MAP4 cache not found: {MAP4_CACHE_PATH}")
    from geass import Geass
    from metadisassembler import MetaDisassembler

    sample = _load_sample()
    output_paths = [OUTPUT_DIR / f"{method.lower()}.jsonl" for method in METHODS]
    geass_worker = Geass(annotate=True, sim_threshold=0.32)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(dir=OUTPUT_DIR) as temp_dir:
        temp_paths = [Path(temp_dir) / path.name for path in output_paths]
        for method, temp_path in zip(METHODS, temp_paths):
            with temp_path.open("w", encoding="utf-8") as results:
                for molecule in tqdm(sample.itertuples(index=False),
                    total=len(sample), desc=method, unit="molecule"):
                    molecule_id = str(molecule.npaid)
                    if method == "GEASS":
                        worker = geass_worker
                    elif method == "BRICS":
                        worker = None
                    else:
                        worker = MetaDisassembler()
                        worker.time_limit = METADI_TIME_LIMIT_S
                    fragments, runtime_s, _ = _run_once(
                        method, worker, molecule.ROMol, molecule.ISOSMILES)
                    record = {
                        "ID": molecule_id,
                        "fragment_smiles": [Chem.MolToSmiles(fragment) for fragment in fragments],
                        "runtime_s": runtime_s,
                        "ok": len(fragments) >= 2,
                    }
                    results.write(json.dumps(record) + "\n")
                    results.flush()
        for temp_path, output_path in zip(temp_paths, output_paths):
            temp_path.replace(output_path)
    print(f"Results saved in {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
