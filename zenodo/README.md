# Reproducing the manuscript results

This guide describes how to reproduce the quantitative NP Atlas and fragmentation benchmark results from the supplied records. It also covers regenerating those records and reproducing the Geass fragmentation and variational graph for the siderophore case study.

Use this directory within the Geass repository. The workflows require the Geass package and its resources, and environment setup uses `environment.yml` at the repository root.

## Archive contents

| Location | Supplied files |
| --- | --- |
| `geass/resources/` | The Metabolic Reference Space (`MRS.pkl.xz`) and its precomputed MAP4 cache (`MRS_map4_minhash.npz`), supplied with Geass. |
| `zenodo/data/` | `npatlas_filtered.csv` contains the structures used by the threshold scan and benchmark. `npatlas_pathway_classes.csv` supplies the NPClassifier assignments for pathway enrichment. |
| `zenodo/1_npatlas/` | `run_threshold_scan.py` and `npatlas_analysis.ipynb`. The `data/` directory contains the compressed MAP4 scan (`npatlas_threshold_scan.jsonl.gz`) and the records filtered at a cutoff of 0.32 (`npatlas_fragmentation.jsonl`). The `results/` directory contains six analysis CSVs. |
| `zenodo/2_benchmarks/` | `benchmark_fragmentation.py`, `benchmark_analysis.ipynb` and the bundled Metabolic Disassembler in `metadisassembler/`. The `data/` directory contains `geass.jsonl`, `brics.jsonl` and `metdis.jsonl`. The `results/` directory contains five analysis CSVs. |
| `zenodo/3_case_study/` | `run_siderophores.py` and `run_siderophore_comparisons.py`, the structures and curated module assignments in `data/`, and `fragmentation.jsonl`, `variational_graph.json` and `mcs.smarts` in `results/`. |

## 1. Set up the environment

From the repository root, create and activate the `geass` environment:

```bash
mamba env create -f environment.yml
mamba activate geass
cd zenodo
```

You can substitute `conda` for `mamba`. The environment installs the local Geass package, MAP4 1.1.3, the notebook dependencies and Pillow for Metabolic Disassembler.

Metabolic Disassembler is supplied in `2_benchmarks/metadisassembler/`. The benchmark imports it directly from that directory, so no separate installation is needed.

Unless otherwise specified, all subsequent commands and file paths are relative to the `zenodo/` directory.

## 2. Regenerate the fragmentation records (optional)

The supplied fragmentation records allow all reported analyses to be reproduced without repeating the fragmentation calculations. To use the supplied records, skip this section and proceed directly to Section 3.

> **Warning:** Both scripts overwrite the supplied files in their respective `data/` directories. Regenerating the fragmentation records may take several hours.

### 2.1. NP Atlas fragmentation

[run_threshold_scan.py](1_npatlas/run_threshold_scan.py) runs Geass on the filtered NP Atlas dataset using a MAP4 similarity cutoff of 0.01. It saves both the complete scan results and the fragmentation records obtained by applying a cutoff of 0.32.

```bash
python 1_npatlas/run_threshold_scan.py
```

The script generates the following files in `1_npatlas/data/`:

- `npatlas_threshold_scan.jsonl.gz`
- `npatlas_fragmentation.jsonl`

### 2.2. Fragmentation benchmark

[benchmark_fragmentation.py](2_benchmarks/benchmark_fragmentation.py) runs Geass, BRICS and Metabolic Disassembler on the same random sample of 10,000 NP Atlas compounds, recording the fragments and runtimes for each method.

```bash
python 2_benchmarks/benchmark_fragmentation.py
```

The script generates the following files in `2_benchmarks/data/`:

- `geass.jsonl`
- `brics.jsonl`
- `metdis.jsonl`

## 3. Reproduce the reported analyses

The following analyses can be performed using either the supplied fragmentation records or those regenerated in Section 2.

Launch JupyterLab from the active `geass` environment:

```bash
jupyter lab
```

Open the following notebooks, select the Python kernel from the `geass` environment and run all cells.

> **Note:** Running the notebooks may overwrite the supplied analysis CSVs in their respective `results/` directories.

### 3.1. NP Atlas analysis

Run [npatlas_analysis.ipynb](1_npatlas/npatlas_analysis.ipynb).

The notebook reads the following input files:

- `1_npatlas/data/npatlas_threshold_scan.jsonl.gz` for the MAP4 score distribution and cutoff sensitivity analysis.
- `1_npatlas/data/npatlas_fragmentation.jsonl` for fragmentation coverage, annotation completeness and pathway enrichment.
- `data/npatlas_pathway_classes.csv` for pathway classification.

The following output files are generated in `1_npatlas/results/`:

| Output | Content | Results in the paper |
| :--- | :--- | :--- |
| `map4_cumulative.csv` and `map4_summary.csv` | MAP4 score distribution and cutoff selection. The supplied scan yields one score per distinct SMILES annotated by similarity, including intact compounds, for a total of 28,435 structures. The 75th percentile is 0.315, which rounds to 0.32. | Supplementary Fig. S1 and cutoff selection |
| `fragmentation_coverage.csv` | Annotation counts and percentages by fragmentation status and annotation strategy. Geass fragmented 22,165 of 36,387 compounds (60.9%). | Fig. 1 |
| `cutoff_sensitivity.csv` | Percentage of fully annotated graphs among fragmented compounds at cutoffs from 0.30 to 0.34 in steps of 0.01. The percentage decreases from 33.2% to 29.0%. | Cutoff sensitivity in the main text |
| `annotation_completeness.csv` | Data for the annotation completeness curves. | Fig. 2 |
| `pathway_enrichment.csv` | Pathway counts, odds ratios and raw and adjusted p-values. The notebook validates the pathway IDs before assigning `Other` to compounds with missing pathway labels. | Supplementary Fig. S2 and Table S1 |

### 3.2. Fragmentation benchmark analysis

Run [benchmark_analysis.ipynb](2_benchmarks/benchmark_analysis.ipynb).

The notebook reads the following input files from `2_benchmarks/data/`:

- `geass.jsonl`
- `brics.jsonl`
- `metdis.jsonl`

It verifies that all three files contain the same 10,000 unique molecule IDs and compares fragmentation runtime, coverage and granularity.

The following output files are generated in `2_benchmarks/results/`:

| Output | Content | Results in the paper |
| :--- | :--- | :--- |
| `runtime_ecdf.csv` | Empirical cumulative distribution of positive runtimes per molecule. | Fig. 3A |
| `runtime_summary.csv` | Runtime and coverage summaries. Geass yielded at least two fragments for 6,091 compounds, BRICS for 8,722 and Metabolic Disassembler for 4,762. | Supplementary Table S2 |
| `granularity_data.csv` | Fragment count and mean fragment size for each successfully fragmented compound. Sizes exclude dummy attachment atoms. | Fig. 3B |
| `granularity_summary.csv` | Mean and median fragment counts and sizes by method. | Supplementary Table S3 |
| `common_subset_granularity.csv` | Mean fragment counts and sizes for the 2,069 compounds fragmented by all three methods. | Common subset comparison in the main text |

## 4. Reproduce the siderophore calculations

### Geass fragmentation and variational graph

`run_siderophores.py` fragments the four compounds in `3_case_study/data/structures.csv` with Geass and applies a MAP4 similarity cutoff of 0.32. The curated enzyme and module assignments are supplied in `3_case_study/data/module_associations.csv`.

Run this command from the `zenodo/` directory with the `geass` environment active.

```bash
python 3_case_study/run_siderophores.py
```

If JupyterLab is still running, execute the command in a separate terminal with the `geass` environment activated.

The script creates `3_case_study/results/` and writes two files.

- `fragmentation.jsonl` contains one Geass fragmentation record per compound and can be read with `ResultCollection`.
- `variational_graph.json` contains the variational graph for enterobactin, salmochelin S4 and cyclic trichrysobactin.

### Fragmentation comparison and maximum common substructure

After generating the Geass records, run the comparison script from the `zenodo/` directory.

```bash
python 3_case_study/run_siderophore_comparisons.py
```

- `3_case_study/results/fragmentation_comparison.jsonl` contains one record per compound with its Geass, BRICS and Metabolic Disassembler fragment SMILES for Supplementary Fig. S3. Repeated fragments are retained so their multiplicities can be counted. The script allows up to 300 seconds per compound for Metabolic Disassembler and records timeouts and other unsuccessful outcomes.
- `3_case_study/results/mcs.smarts` contains the maximum common substructure for enterobactin, salmochelin S4 and cyclic trichrysobactin (Fig. 6C), calculated with the default settings of RDKit `FindMCS`.

To generate just the SMARTS file, run the comparison script with `--mcs-only`.

