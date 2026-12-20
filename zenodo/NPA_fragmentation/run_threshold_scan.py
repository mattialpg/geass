#!/usr/bin/env python3
"""Generate the low-threshold NP Atlas MAP4 scan used for cutoff analysis."""

from __future__ import annotations

import os
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
INPUT_RELATIVE_PATH = Path("zenodo/NPA_fragmentation/data/npatlas_filtered.csv")
OUTPUT_RELATIVE_PATH = Path(
    "zenodo/NPA_fragmentation/results/npatlas_threshold_scan.jsonl"
)
SIM_THRESHOLD = 0.01


def main() -> None:
    if len(sys.argv) > 1:
        raise SystemExit(
            "This script has no command-line options; edit its path constants."
        )
    input_path = REPO_ROOT / INPUT_RELATIVE_PATH
    output_path = REPO_ROOT / OUTPUT_RELATIVE_PATH
    if not input_path.is_file():
        raise FileNotFoundError(f"Input CSV not found: {input_path}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = output_path.with_name(
        f".{output_path.stem}.{os.getpid()}.tmp{output_path.suffix}"
    )
    sys.path.insert(0, str(REPO_ROOT))
    from geass import Geass

    print(f"Scanning NP Atlas with MAP4 threshold {SIM_THRESHOLD:.2f}.")
    engine = Geass(annotate=True, sim_threshold=SIM_THRESHOLD)
    try:
        engine.fragment_csv(
            input_path,
            output=temp_path,
            smiles_column="ISOSMILES",
            id_column="npaid",
        )
        os.replace(temp_path, output_path)
    except BaseException:
        temp_path.unlink(missing_ok=True)
        raise
    print(f"Saved threshold-scan results to {output_path}")


if __name__ == "__main__":
    main()
