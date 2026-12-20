#!/usr/bin/env python3
"""Generate the low-threshold NP Atlas MAP4 scan used for cutoff analysis."""

import copy
import gzip
import shutil
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
INPUT_PATH = REPO_ROOT / "zenodo/data/npatlas_filtered.csv"
OUTPUT_PATH = REPO_ROOT / "zenodo/1_npatlas/data/npatlas_threshold_scan.jsonl.gz"
FRAGMENTATION_PATH = REPO_ROOT / "zenodo/1_npatlas/data/npatlas_fragmentation.jsonl"

sys.path.insert(0, str(REPO_ROOT))
from geass import Geass

SIM_THRESHOLD = 0.01
SIMILARITY_CUTOFF = 0.32


def main():

    print(f"Scanning NP Atlas with MAP4 threshold {SIM_THRESHOLD:.2f}.")
    engine = Geass(annotate=True, sim_threshold=SIM_THRESHOLD)
    scan_path = OUTPUT_PATH.with_suffix("")
    engine.fragment_csv(INPUT_PATH, scan_path, smiles_column="ISOSMILES", id_column="npaid")

    with scan_path.open("rb") as source, gzip.open(OUTPUT_PATH, "wb") as compressed:
        shutil.copyfileobj(source, compressed)
    scan_path.unlink()

    scan_records = pd.read_json(OUTPUT_PATH, lines=True).to_dict(orient="records")
    results_records = copy.deepcopy(scan_records)
    for record in results_records:
        if record["status"] == "error":
            raise ValueError(f"Threshold scan failed for {record['molecule_id']}")
        for fragment in record["fragments"]:
            if (fragment["annotation_status"] == "similarity"
                and fragment["similarity"] < SIMILARITY_CUTOFF):
                fragment.update(annotation_status="none", muid=None, similarity=0.0)

    FRAGMENTATION_PATH.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results_records).to_json(FRAGMENTATION_PATH,
        orient="records", lines=True, force_ascii=False, double_precision=15)

    print(f"Saved threshold-scan results to {OUTPUT_PATH}")
    print(f"Saved results at MAP4 cutoff {SIMILARITY_CUTOFF:.2f} to {FRAGMENTATION_PATH}")


if __name__ == "__main__":
    main()
