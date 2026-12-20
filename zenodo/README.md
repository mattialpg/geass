# Reproducing the manuscript analyses

This guide covers the Natural Products Atlas (NP Atlas) analysis and the comparison of Geass, BRICS and Metabolic Disassembler. Run all terminal commands from the `geass/` directory, which contains `environment.yml`.

## 1. Set up the environment

Create the `geass` environment and activate it.

```bash
mamba env create -f environment.yml
mamba activate geass
```

If you use Conda, replace `mamba` with `conda` in both commands. The environment installs Geass, MAP4 1.1.3 and the notebook dependencies.

## 2. Reproduce NP Atlas fragmentation

To reproduce the choice of MAP4 cutoff reported in the paper, run the following command.

```bash
python zenodo/NPA_fragmentation/run_threshold_scan.py
```

The script reads the filtered NP Atlas dataset from `zenodo/NPA_fragmentation/data/npatlas_filtered.csv` and saves the results to `zenodo/NPA_fragmentation/results/npatlas_threshold_scan.jsonl`. The output file contains fragmentation and annotation records from the scan at a MAP4 similarity cutoff of 0.01, including the best match score for each structure annotated by similarity. The scan may take several hours, so you can use the precomputed file in `zenodo/NPA_fragmentation/results/` to run the analysis in step 3.

## 3. Reproduce the NP Atlas analysis

To reproduce the data reported in the paper’s NP Atlas analysis, open the notebook `npatlas_analysis.ipynb` in JupyterLab, select the `geass` kernel, and run all cells.

The notebook reads the precomputed scan and applies the cutoff selected from its score distribution. It saves `npatlas_fragmentation.jsonl` in `zenodo/NPA_analysis/results/` and the summary CSVs in `zenodo/NPA_fragmentation/results/`. The printed summaries appear in the notebook.

| Output | Content | Results in the paper |
| --- | --- | --- |
| `npatlas_map4_cumulative.csv` | Cumulative distribution of the best MAP4 match scores. | Supplementary Fig. S1 |
| Printed MAP4 score summary | The 75th percentile of the best match scores, rounded to 0.32. | MAP4 cutoff selection in the main text and Supplementary Fig. S1 |
| `npatlas_fragmentation.jsonl` | Fragmentation records with similarity assignments filtered at the cutoff of 0.32. | Input to the analyses for Figs. 1 and 2, Supplementary Fig. S2 and Table S1 |
| Printed coverage summary | Counts and percentages for fragmentation and annotation coverage, including 22,165 fragmented compounds (60.9%). | Fig. 1 |
| Printed cutoff sensitivity summary | Percentage of fragmented compounds with fully annotated graphs at each cutoff, from 33.2% at 0.30 to 29.0% at 0.34. | MAP4 cutoff sensitivity in the main text |
| `annotation_completeness.csv` | Data for the annotation completeness curves. | Fig. 2 |
| `npatlas_pathway_enrichment.csv` | NPClassifier pathway enrichment results, including odds ratios and p-values adjusted for multiple comparisons. | Supplementary Fig. S2 and Table S1 |

## 4. Reproduce benchmark fragmentation

To regenerate the benchmark results, run Geass, BRICS and Metabolic Disassembler on the same sample of 10,000 filtered NP Atlas compounds.

If `geass/resources/MRS_map4_minhash.npz` is missing, build the MAP4 cache first.

```bash
python -c "from geass import Geass; Geass(annotate=True, sim_threshold=0.32)"
```

Run the benchmark script.

```bash
python zenodo/benchmarks/fragmentation_benchmark.py
```

The script saves one JSONL file per method in `zenodo/benchmarks/results/`. Each record includes the fragments, runtime and fragmentation outcome for one compound. In order to avoid long fragmentation runs, you can use the precomputed JSONL files in the results folder to go directly to step 5.

## 5. Reproduce the benchmark analysis

To reproduce the data reported in the paper’s benchmark comparison, open `zenodo/benchmarks/benchmark_analysis.ipynb` in JupyterLab, select the `geass` kernel, and run all cells.

The notebook reads the precomputed results for Geass, BRICS and Metabolic Disassembler from `geass.jsonl`, `brics.jsonl` and `metdis.jsonl` in `zenodo/benchmarks/results/`. It saves the summary CSVs in the same folder and displays the summary tables in the notebook.

| Output | Content | Results in the paper |
| --- | --- | --- |
| `runtime_ecdf.csv` | Cumulative distribution of runtimes per molecule for each method. | Fig. 3A |
| Runtime and coverage summary | Runtime statistics and the number and percentage of compounds fragmented by each method. | Supplementary Table S2 |
| `granularity_data.csv` | Fragment count and mean fragment size for each successfully fragmented compound. | Fig. 3B |
| Granularity summary | Mean and median fragment counts and fragment sizes by method. | Supplementary Table S3 |
