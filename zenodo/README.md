# Geass reproducibility archive (staging)

This is a **curated staging archive**, not an existing Zenodo DOI. It
contains inputs, previously generated results and reproduction code for
three manuscript analyses. The Geass implementation, reaction SMARTS
and compressed Metabolic Reference Space are provided by the software
repository and are not duplicated here.

## Layout

- `data/`: filtered NP Atlas, archived fragment/annotation/graph results
  and NPClassifier pathway-class assignments.
- `analysis/npatlas_analysis.ipynb`: fragmentation coverage, annotation
  completeness, class enrichment, threshold diagnostics and figures.
- `analysis/benchmark_analysis.ipynb`: runtime and fragmentation-granularity
  statistics from **completed** benchmark measurements.
- `benchmarks/fragmentation/fragmentation_benchmark.py`: a repeatable
  10,000-compound Geass/BRICS/MetaDi run, saving the sampled molecules,
  measurements and experiment metadata.
- `benchmarks/comparison_methods/metadisassembler/`: comparison method
  needed to run the benchmark.
- `case_study/reproduce_siderophores.py`: four structural inputs, their
  molecular and variational graphs, MCS and manually associated enzymes.

The `analysis/` notebooks discover the repository root from the working
directory and do not use historical absolute paths.

## Reproducibility status

**Not yet ready for final Zenodo deposition.**

1. The archived NP Atlas fragmentation CSV contains **22,160** fragmented
   structures of 36,387, whereas the current manuscript reports **24,872**.
   The analysis notebook reports this mismatch. The original threshold
   selection data for Supplementary Fig. S1 are also not fully available.
2. The **10,000-compound comparative benchmark has not been run or verified**
   in this archive. The benchmark notebook requires all 30,000 per-method
   observations. The deleted 300-compound pilot is not valid evidence for
   the reported 10,000-molecule statistics.
3. Full execution and figure-by-figure verification of the two new
   notebooks remain outstanding. The siderophore script regenerates graph
   structures but not manual publication styling.
4. Confirm redistribution rights for NP Atlas, the bundled MRS and the
   comparison-method implementation. Record the final tagged Geass
   release, analysis dependencies and hardware with the deposit.

For notebook inputs, dependencies and output paths, see
`analysis/README.md`. For the benchmark protocol, see
`benchmarks/README.md`. This archive's `manifest.json` lists all
tracked files and Git blob identifiers; it is not a Zenodo DOI.
