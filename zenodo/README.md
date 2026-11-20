# Geass publication reproducibility archive

This directory contains the inputs, archived results and reproduction
programmes associated with the Geass manuscript. It is a **staging archive**,
not a published Zenodo deposit. The Geass source code, reaction templates and
compressed MRS are maintained in the parent repository.

Each of the three analysis folders contains its own source data or reference
implementation, analysis code and (once verified) reported outputs:

- `NPA_analysis/`: `npatlas_analysis.ipynb` and `data/`, containing the
  filtered NP Atlas, fragment and annotation tables, molecular graphs,
  node-level observations and NPClassifier pathway labels.
- `case_study/`: `reproduce_siderophores.py`, containing the four
  siderophore SMILES, graph and MCS generation code and manually curated
  enzyme/module associations.
- `benchmarks/`: `fragmentation_benchmark.py`,
  `benchmark_analysis.ipynb` and `comparison_methods/metadisassembler/`.

The folder layout is deliberately shallow. There are no additional README
files inside the three analysis folders.

## Reproduce NP Atlas statistics

Open `NPA_analysis/npatlas_analysis.ipynb` in JupyterLab. It first
runs Geass fragmentation and MRS annotation on the full filtered dataset
(`NPA_analysis/data/npatlas_filtered.csv`) with MAP4 threshold 0.32, unless
matching output files already exist. Newly computed results are written to
`NPA_analysis/outputs/npatlas_fragmentation.jsonl` and
`npatlas_fragmentation_summary.csv`. Subsequent cells read this JSONL and
the archived `npatlas_pathway_classes.csv` to regenerate manuscript statistics
and figures. The original datasets in `data/` are never overwritten. An
existing complete run is reused only if its input checksum and settings match;
to repeat fragmentation deliberately, move or remove the output files.

Install `matplotlib`, `scipy` and `statsmodels` in addition to the
main Geass dependencies.

**Data discrepancy:** earlier archived records yield 22,160 fragmented
compounds versus 24,872 in the manuscript. A new Geass run may differ from
both counts and is checked explicitly. Archived results remain available
for comparison, but are not used for the new figures. The current Geass
annotation API discards rejected similarity scores, so this workflow cannot
recover the full best-hit distribution underlying Supplementary Fig. S1.

## Reproduce the siderophore case study

From the repository root:

```bash
python zenodo/case_study/reproduce_siderophores.py
```

Outputs are written to `case_study/results/`: individual structured
fragmentation results, molecular and variational graphs, an MCS and manual
enzyme/module associations. These outputs have **not yet been executed and
verified against the manuscript**, so they are not included in this archive.
Do not treat manual enzyme/module associations as predictions by Geass.

## Reproduce the comparative benchmark

From the repository root:

```bash
python -m pip install plotly kaleido Pillow CairoSVG matplotlib
python zenodo/benchmarks/fragmentation_benchmark.py
```

The runner samples 10,000 molecules from
`NPA_analysis/data/npatlas_filtered.csv`, using seed 42, Geass MRS annotation
with MAP4 threshold 0.32 and no MetaDi time limit by default. It records the
sample, measurements and provenance in `benchmarks/results_10000/`. The
`benchmarks/benchmark_analysis.ipynb` notebook checks for complete
measurements and generates the associated statistics in `benchmarks/outputs/`.

**No complete 10,000-molecule benchmark results are included.** The 300-
molecule pilot cannot substantiate the manuscript numbers, and a new run
must not be presented as the historical experiment.

## Before publication

Validate the case-study graph outputs, reconcile NP Atlas and benchmark
results with the manuscript, verify redistribution permissions for NP Atlas,
MRS and MetaDi and identify the final tagged Geass release. The root-level
`manifest.json` enumerates this archive's Git blob identifiers.
