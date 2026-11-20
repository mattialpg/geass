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

Open `NPA_analysis/npatlas_analysis.ipynb` in JupyterLab. It reads
`NPA_analysis/data/npatlas_filtered.csv`,
`npatlas_fragment_annotations.csv` and
`npatlas_pathway_classes.csv`, and exports recomputed tables and figures to
`NPA_analysis/outputs/`.

Install `matplotlib`, `scipy` and `statsmodels` in addition to the
main Geass dependencies.

**Data discrepancy:** the archived fragmentation records give 22,160
fragmented compounds versus 24,872 in the current manuscript. The notebook
reports this explicitly rather than replacing calculated results with
manuscript values. The original best-hit distribution underlying
Supplementary Fig. S1 has not been fully recovered.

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
