# Geass publication reproducibility archive

This directory contains inputs, analysis programmes and archived results
for the Geass manuscript. It is a **staging archive**, not a published Zenodo
record. The Geass package, reaction rules and bundled MRS remain in the
repository root.

The material is organised by manuscript analysis:

- `NPA_analysis/`: filtered NP Atlas molecules, archived fragments, annotations
  and graphs, NPClassifier assignments and an analysis notebook.
- `case_study/`: siderophore structures, molecular and variational graph
  construction, MCS and manually curated module associations.
- `benchmarks/`: Geass, BRICS and MetaDi comparison implementation, the
  10,000-molecule benchmark runner and an analysis notebook.

## NP Atlas analysis

Open `NPA_analysis/npatlas_analysis.ipynb` in JupyterLab. It reads
`NPA_analysis/data/`, calculates fragmentation coverage, graph annotation
completeness, pathway enrichment and threshold sensitivity, and writes
derived statistics and plots to `NPA_analysis/outputs/`.

Additional Python dependencies: `matplotlib`, `scipy` and `statsmodels`.

**Known source mismatch:** archived NP Atlas records yield 22,160
fragmented compounds, while the manuscript reports 24,872 of 36,387.
The notebook identifies the discrepancy instead of substituting values.
The original Supplementary Fig. S1 threshold-selection dataset is missing.

## Siderophore case study

Run from the repository root:

```bash
python zenodo/case_study/reproduce_siderophores.py
```

The script contains the four input structures and produces Geass results,
GraphML molecular and variational graphs, an MCS and manually assigned
enzyme/module associations under `case_study/results/`. Manuscript figure
styling was applied separately and is not reconstructed.

## Comparative benchmark

Install the required plotting dependencies and execute:

```bash
python -m pip install plotly kaleido Pillow CairoSVG matplotlib
python zenodo/benchmarks/fragmentation/fragmentation_benchmark.py
```

The runner samples 10,000 molecules from
`NPA_analysis/data/input/NPAtlas_filtered.csv` (seed 42), with Geass
MRS annotation enabled at MAP4 cutoff 0.32 and unlimited MetaDi search.
It saves sampled structures, individual measurements and configuration
in `benchmarks/fragmentation/results_10000/`.

After completing the run, open `benchmarks/benchmark_analysis.ipynb`
to calculate runtime, robustness and granularity summaries. Its outputs
go to `benchmarks/outputs/`. The notebook rejects incomplete runs.

**No completed 10,000-molecule benchmark is included.** The earlier
300-molecule pilot was removed because it does not support the manuscript
claims. New benchmark timings cannot be presented as historical measurements.

## Before deposition

Reconcile manuscript figures and counts with the archived data and newly
executed analyses. Confirm the software release and redistribution rights
for NP Atlas, MRS and the bundled MetaDi implementation. The root
`manifest.json` records the archive's Git blobs and sizes.
