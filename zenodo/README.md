# Geass publication reproducibility files

This is a **curated staging directory**, not a published Zenodo deposit. It
contains only the inputs, derived datasets and analysis programs associated
with the current Geass manuscript. Geass itself, its reaction templates and
the compressed Metabolic Reference Space are distributed by the software
repository, not duplicated here.

## What is included

- `data/input/NPAtlas_filtered.csv`: standardised, filtered NP Atlas input.
- `data/processed/NPA_fragmentation/`: archived fragmentation, annotation
  and molecular graph data underlying NP Atlas statistics.
- `analysis/article/analysis.ipynb`: source analysis for article figures
  and statistics, kept pending a portable execution/path audit.
- `analysis/NPA_visualisation/NPA_npclassifier.csv` and
  `NPA_visualisation.ipynb`: pathway-level labels and source analysis.
- `benchmarks/fragmentation/fragmentation_benchmark.py`: corrected script for
  the manuscript's 10,000-molecule Geass, BRICS and MetaDi comparison.
- `benchmarks/comparison_methods/metadisassembler/`: comparison-method code
  and library required by the benchmark.
- `case_study/reproduce_siderophores.py`: four case-study structures,
  molecular graphs, family variational graph and MCS with manual module
  association provenance.

See each subdirectory README for input provenance and execution limitations.
The supplied NP Atlas graph JSONL is from the earlier analysis workflow, and
**is not the same schema** as the new `FragmentationResult` JSONL export.

## Reproduction and current limitations

Install Geass from the repository root, together with the analysis dependencies
described in `benchmarks/README.md`.

1. NP Atlas analysis: use the retained filtered data, derived results and
   article notebooks. The notebooks retain historical absolute file paths and
   must be normalised and validated before claiming fully executable
   reproduction of all manuscript figures.
2. Case study: run `python zenodo/case_study/reproduce_siderophores.py`.
   Outputs are structural graph data, not the publication's manually styled
   figure panels. Enzyme/module labels are interpretative assignments rather
   than computational predictions.
3. Method benchmark: run
   `python zenodo/benchmarks/fragmentation/fragmentation_benchmark.py`.
   It saves a fixed 10,000-molecule sample and per-execution data, with
   Geass annotation enabled, threshold 0.32 and unlimited MetaDi search by
   default. The outputs are generated only after execution.

**No genuine 10,000-molecule results are included at this revision.** The
earlier 300-molecule pilot and figures derived from it were removed from this
staging tree because they cannot substantiate the manuscript's 10,000-molecule
performance numbers. A new complete experiment is required, and a new
measurement must not be represented as the original experiment.

Software and input versions, run settings, hardware characteristics and
the exact sampled IDs must be documented alongside completed benchmark
results. The Zenodo record should cite the final tagged software commit.

## Distribution rights

Confirm redistribution rights for the NP Atlas input/derived data, the
MRS bundled with Geass and the third-party MetaDi implementation before
public deposition. Do not assume these assets share the software licence.
