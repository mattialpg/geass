# Manuscript-scale fragmentation benchmark

Run from the **repository root**, after installing Geass and the optional
benchmark dependencies (Plotly, Kaleido, Pillow and CairoSVG):

```bash
python -m pip install plotly kaleido Pillow CairoSVG
python zenodo/benchmarks/fragmentation/fragmentation_benchmark.py
```

The default protocol is intended to match the manuscript description:

- Input population: `zenodo/data/input/NPAtlas_filtered.csv`.
- Random selection of **10,000 molecules**, `random_state=42`.
- **One recorded execution** per molecule and method, sequentially.
- Geass **with MRS annotation**, MAP4 threshold **0.32**.
- BRICS `BRICSDecompose` and bundled MetaDi comparison implementation.
- MetaDi internal time limit disabled by default (`--metadi-time-limit 0`).
- Runtime measures processing; instantiation and MRS initialisation are
  recorded separately as setup time, not included in the reported method
  runtime.

The runner writes `results_10000/sample.csv`, `runs.csv`,
`fragments.jsonl` and `metadata.json`. It can resume a partial run
with matching metadata and saved sample. Only a **complete** set of
10,000 × 3 observations is accepted for aggregate tables and Fig. 5 plots.
It writes `fig5a`, `fig5b` and `fig5` in the selected output formats.

The recorded pilot contained only 300 compounds × three methods, Geass
annotation disabled and a 20-second MetaDi limit. Those pilot measurements
and derived plots are **not manuscript-scale evidence** and were removed
from the current staging archive. A full 10,000-compound run has **not
yet been executed or verified** in this repository. The script is a
repeatable protocol, not a substitute for primary observations.

Report the machine/CPU, OS, exact dependency versions and software
commit with the completed data. Benchmark timings depend on this environment.
The input population must be reconciled with the manuscript's 36,387
filtered structures. Historical results cannot be inferred from the
new runner if the original experimental settings or software differed.
