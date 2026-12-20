# Reproducing the manuscript analyses

This guide reproduces the quantitative NP Atlas and fragmentation benchmark results from the supplied records. It also provides the commands for fresh runs and for the computational part of the siderophore case study. Run terminal commands from the `geass/` directory.

## Archive contents

| Path | Contents |
| --- | --- |
| `zenodo/data/` | Shared filtered NP Atlas structures and NPClassifier pathway assignments. |
| `zenodo/1_npatlas/` | Threshold scan script, analysis notebook and compressed reference scan in `reference/`. |
| `zenodo/2_benchmarks/` | Benchmark script, analysis notebook, bundled Metabolic Disassembler and the three original JSONL files in `reference/`. |
| `zenodo/3_case_study/` | Siderophore workflow and supplementary structure input. |

The compressed scan and the original benchmark JSONLs are included in this repository. A complete copy of this tree includes the same input records. Scripts write fresh runs to `generated/`, and notebooks write derived outputs to `results/`. Neither writes into `reference/`.

## 1. Set up the environment

```bash
mamba env create -f environment.yml
mamba activate geass
jupyter lab
```

You can substitute `conda` for `mamba`. The environment installs the local Geass package, MAP4 1.1.3, the notebook dependencies and Pillow for Metabolic Disassembler. [analysis-versions.txt](analysis-versions.txt) records the package versions observed when checking the notebooks on the supplied data. The original software lockfile and benchmark hardware were not recorded in the supplied materials.

Metabolic Disassembler (MetaDi) is supplied in `zenodo/2_benchmarks/metadisassembler/`. The benchmark imports it directly from that folder, so no separate installation is needed.

## 2. Reproduce the results from the supplied records

1. Open `zenodo/1_npatlas/npatlas_analysis.ipynb`, select the `geass` kernel and run all cells. The notebook reads `reference/npatlas_threshold_scan.jsonl.gz`, selects a cutoff and saves the derived records and CSVs in `zenodo/1_npatlas/results/`.
2. Open `zenodo/2_benchmarks/benchmark_analysis.ipynb` and run all cells with the same kernel. The notebook reads `geass.jsonl`, `brics.jsonl` and `metdis.jsonl` from `zenodo/2_benchmarks/reference/`. It checks that each file has 10,000 unique molecule IDs and that the three methods used the same compounds. The CSVs are saved in `zenodo/2_benchmarks/results/`.

### Expected NP Atlas outputs

| Output | Content | Results in the paper |
| --- | --- | --- |
| `map4_cumulative.csv` and `map4_summary.csv` | The score distribution and the cutoff selected by rounding the 75th percentile to 0.32. The notebook uses one best score per distinct SMILES annotated by similarity, including intact compounds. The reference scan yields 28,435 such structures. | Supplementary Fig. S1 and cutoff selection |
| `npatlas_fragmentation.jsonl` | One record per input compound, with similarity assignments below the selected cutoff removed. | Input for Figs. 1 and 2, Supplementary Fig. S2 and Table S1 |
| `fragmentation_coverage.csv` | Annotation counts and percentages by fragmentation status and annotation strategy. Geass fragmented 22,165 of 36,387 compounds (60.9%). | Fig. 1 |
| `cutoff_sensitivity.csv` | Fully annotated graphs among fragmented compounds at cutoffs from 0.30 to 0.34 in steps of 0.01. The percentage decreases from 33.2% to 29.0%. | Cutoff sensitivity in the main text |
| `annotation_completeness.csv` | Data for the annotation completeness curves. | Fig. 2 |
| `pathway_enrichment.csv` | Pathway counts, odds ratios, and raw and adjusted p-values. The notebook validates the pathway IDs before assigning `Other` to compounds with missing pathway labels. | Supplementary Fig. S2 and Table S1 |

### Expected benchmark outputs

| Output | Content | Results in the paper |
| --- | --- | --- |
| `runtime_ecdf.csv` | Cumulative distribution of runtimes per molecule. | Fig. 3A |
| `runtime_summary.csv` | Runtime and coverage summaries. Geass fragmented 6091 compounds, BRICS 8722, and Metabolic Disassembler 4762. | Supplementary Table S2 |
| `granularity_data.csv` | Fragment count and mean fragment size for each successfully fragmented compound. | Fig. 3B |
| `granularity_summary.csv` | Mean and median fragment counts and sizes by method. | Supplementary Table S3 |
| `common_subset_granularity.csv` | Mean fragment counts and sizes on the 2069 compounds fragmented by all three methods. | Common subset comparison in the main text |

## 3. Regenerate the fragmentation records

To regenerate the MAP4 threshold scan, run Geass on the 36,387 filtered NP Atlas compounds at a permissive cutoff of 0.01.

```bash
python zenodo/1_npatlas/run_threshold_scan.py
```

The scan can take several hours and saves `zenodo/1_npatlas/generated/npatlas_threshold_scan.jsonl`. In the NP Atlas notebook, set `USE_GENERATED = True` to analyse those records. The derived outputs go to `zenodo/1_npatlas/results/regenerated/`.

To regenerate the benchmark, use the same filtered input and sample 10,000 compounds with seed 2026. If `geass/resources/MRS_map4_minhash.npz` is missing, initialise it first.

```bash
python -c "from geass import Geass; Geass(annotate=True, sim_threshold=0.32)"
```

Run the benchmark script to produce one JSONL per method.

```bash
python zenodo/2_benchmarks/benchmark_fragmentation.py
```

The script saves the new files to `zenodo/2_benchmarks/generated/` after all methods finish. Set `USE_GENERATED = True` in the benchmark notebook to analyse them. The derived outputs go to `zenodo/2_benchmarks/results/regenerated/`. The archived runtimes total about 5 minutes for Geass, 6 seconds for BRICS and 22.5 hours for Metabolic Disassembler. Use these totals only as estimates when planning a rerun.

## 4. Reproduce the siderophore calculations

```bash
python zenodo/3_case_study/run_siderophores.py
```

The script uses the four structures from the earlier manuscript workflow in `structures.csv` and saves the fragmentation comparisons and Geass graph records in `zenodo/3_case_study/results/`. It also saves the variational graph and the RDKit maximum common substructure for enterobactin, salmochelin S4 and cyclic trichrysobactin. The computational outputs support Figs. 4–6 and Supplementary Fig. S3. The enzyme and module assignments in `module_associations.csv` were curated manually from the sources cited in the paper. The case study rerun allows up to 300 seconds per compound for Metabolic Disassembler.

## Data provenance and reproducibility

- **NP Atlas input.** The paper used Natural Products Atlas 3.0, release `2024_09`. The filtered table retains the source NP Atlas identifiers and stores the standardised structures in `ISOSMILES`. The paper describes rejecting invalid valences and compounds with elements outside H, C, N, O, F, P, S, Cl, Br and I, retaining the largest component, applying RDKit cleanup, neutralising charges where possible and removing duplicate structures. The supplied pathway file includes the NPClassifier assignments used in the analysis. The source CSVs retain their original ID column names. The workflows use `molecule_id` internally and in newly generated records.
- **Metabolic Reference Space.** The supplied `geass/resources/MRS.pkl.xz` contains the reference structures assembled from KEGG release 118.1 and LIPID MAPS (accessed 1 May 2026), as reported in the paper. Geass builds the MAP4 cache when needed. Cache construction precedes benchmark timing.
- **Metabolic Disassembler.** The benchmark uses the bundled implementation of [Amano et al. (2019)](https://doi.org/10.1186/s12859-019-3183-9) and the bundled building unit library. The source snapshot is the one present in this repository at commit `6bcca54`. Its exact upstream version is unrecorded. The local adapter uses package-relative imports and library paths and disables image and text outputs during the benchmark. A fresh run uses a separate worker process with one 20-second deadline per molecule, records the execution outcome, and assigns a runtime of 20 seconds to timed-out queries.
- **Recorded timing.** The archived Geass measurements include molecular standardisation, fragmentation and MRS annotation. BRICS and Metabolic Disassembler run without additional annotation. The scripts initialise shared resources before timing. The original Metabolic Disassembler file has 3092 explicit timeout labels and 3125 records at exactly 20 seconds. The notebook reports the labels as supplied, and the runtime curve uses all recorded times. The archive alone does not establish that the original measurements used the new single-deadline implementation. Fresh timings depend on hardware and software versions.
- **Numerical precision.** The notebooks preserve the numerical precision available in their inputs. Routine CSV exports keep that precision, while presentation summaries may be rounded. The MAP4 cutoff is deliberately rounded to two decimal places before it is applied.
