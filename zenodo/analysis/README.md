# Manuscript analysis notebooks

The two notebooks replace historical research notebooks with portable,
self-contained analyses. Open either notebook in JupyterLab from a Geass
checkout. Input paths are resolved relative to the repository root rather
than to the user's machine.

## NP Atlas: `npatlas_analysis.ipynb`

Reads:

- `zenodo/data/input/NPAtlas_filtered.csv`
- `zenodo/data/processed/NPA_fragmentation/NPA_fragments_map4.csv`
- `zenodo/data/processed/NPA_npclassifier.csv`

Requires `pandas`, `numpy`, `matplotlib`, `scipy` and `statsmodels`.
Recomputes fragmentation and annotation counts (Fig. 3), graph completeness
(Fig. 4), pathway enrichment (Supplementary Fig. S2 and Table S1), threshold
sensitivity and an archived-score diagnostic. Saves tables and plots in
`zenodo/analysis/outputs/npatlas/`. These figures use simple reproducible
rendering rather than the paper's final manually styled graphics.

**Important:** the archived fragmentation CSV gives **22,160 fragmented
compounds** out of **36,387**. The current manuscript reports **24,872**
fragmented compounds. The archived `Similarity` score distribution also
does not recover the stated **0.32** 75th-percentile selection. These outputs
are therefore **not a verified reproduction of the final paper**. The
notebook prints these discrepancies and saves actual values. Supplementary
Fig. S1 specifically requires the original cutoff-selection data or a
new equivalent run. Do not substitute the diagnostic histogram for it.

## Benchmark: `benchmark_analysis.ipynb`

Reads the output of
`zenodo/benchmarks/fragmentation/fragmentation_benchmark.py`, specifically
`results_10000/sample.csv`, `runs.csv` and `metadata.json`.
Requires `pandas`, `numpy` and `matplotlib`.

The notebook validates sample size, method coverage, annotation settings and
a complete **30,000-observation** run before creating runtime/robustness
statistics (Supplementary Table S2), granularity statistics (Supplementary
Table S3) and Fig. 5 panels. Results are saved under
`zenodo/analysis/outputs/benchmark/`.

**No 10,000-compound benchmark data are included yet.** The notebook will
raise a clear `FileNotFoundError` until the run is completed, rather than
pretending the removed 300-compound pilot reproduces the manuscript.

## Running

From the repository root:

```bash
python -m pip install -e .
python -m pip install jupyterlab matplotlib scipy statsmodels
jupyter lab
```

Run the notebooks in order from the first cell. The notebook output files
are generated analyses, not replacements for the archived raw inputs.
