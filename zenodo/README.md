# Geass publication reproducibility archive (staging)

This directory stages files for a future standalone Zenodo deposit. No DOI has been assigned and this is not yet a verified reproducibility bundle.

**Source:** `mattialpg/geass`, branch `develop`, commit `1a4df3b9c53b5fe5109521fdd44f8a229f938e11`.
All 158 originally tracked files have been retained either here or in the streamlined software tree. Large files were relocated by their original Git blob identifiers. See `manifest.json` for each old and new path.

## Contents

- `data/input/`: NP Atlas and upstream source snapshots used in research.
- `data/reference/`: tracked, derived reference tables and models.
- `data/processed/`: molecular fragmentation outputs.
- `data/provenance/`: reaction sources and preparation code.
- `analysis/`: NP Atlas, clustering, graph similarity, visualisation and database-preparation notebooks.
- `benchmarks/`: Geass/BRICS/MetaDi comparisons, timing results and comparison implementation.
- `figures/`: manuscript figure assets and styling code.
- `results/`: supplementary outputs not yet categorised for final deposition.
- `legacy/`: superseded experiments preserved for traceability.

## Outstanding before Zenodo publication

1. The generated annotation files `MUDB.pkl`, `MUDB_map4.npz` and `MUDB_atompair.npz` were excluded by the original `.gitignore` and **were not present in the tracked source tree**. Recover or regenerate them before claiming end-to-end reproducibility.
2. Historical notebooks and experiment scripts may refer to their original paths or local machine directories. The archive has been restructured but is not yet fully path-normalised.
3. Confirm redistribution permissions for source datasets and the third-party Metabolic Disassembler code before releasing this directory publicly through Zenodo.
4. Freeze a tested dependency environment and verify each figure against final paper numbers before deposit.
5. The recorded fragmentation comparison in `benchmarks/fragmentation/fragmentation_benchmark/` comes from 300 compounds times three methods, with one recorded result per compound/method, not five complete replicates. Preserve its original provenance.

Run software examples from the repository root, or install the Geass package. The future Zenodo archive should identify the matching software commit or release explicitly.
