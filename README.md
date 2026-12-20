# Geass

Geass fragments natural-product molecular structures using curated, biosynthetically informed reaction templates. It represents the resulting structural units as molecular graphs and optionally annotates them against the Metabolic Reference Space (MRS) using exact InChIKey matching and MAP4 similarity.

## Installation

Python 3.10 or later is required.

### Install a release

Create a Conda environment with MAP4 1.1.3 from Bioconda, then install the wheel from the [Geass v0.1.0 release](https://github.com/mattialpg/geass/releases/tag/v0.1.0).

```bash
conda create -n geass-release --override-channels -c conda-forge -c bioconda python=3.15 pip map4=1.1.3 pandas networkx pyyaml
conda activate geass-release
python -m pip install "https://github.com/mattialpg/geass/releases/download/v0.1.0/geass-0.1.0-py3-none-any.whl"
```

The wheel includes the precomputed MAP4 cache, so MRS annotation is available after installation.

### Install from source

To run the manuscript notebooks or work on Geass itself, clone the repository. Use [Miniforge](https://github.com/conda-forge/miniforge) to create the supplied Conda environment from the repository root.

```bash
mamba env create -f environment.yml
mamba activate geass
```

The environment installs Geass in editable mode. In an existing environment with MAP4 1.1.3, you can install the package and its optional analysis dependencies with `python -m pip install -e ".[analysis]"`.

On the first annotated run from a fresh checkout, Geass builds `geass/resources/MRS_map4_minhash.npz` from the supplied MRS. Geass needs write access to this directory to create the cache and reuses it on subsequent runs. Fragmentation with `annotate=False` does not require the annotation resources to be initialised.

## Basic usage

```python
from geass import Geass

smiles = "CC(=O)NCC(=O)O"

# Fragment without MRS annotation.
engine = Geass(annotate=False)
result = engine.fragment(smiles, molecule_id="example")

print(result.status)
print([fragment.smiles for fragment in result.fragments])

# Preserve fragment connectivity as a NetworkX MultiGraph.
graph = result.to_networkx()
```

To assign MRS identifiers, instantiate `Geass(annotate=True, sim_threshold=0.32)`. The default similarity threshold is `0.35`; the manuscript's NP Atlas analysis explicitly uses `0.32`.

Tailoring templates mark the released group's attachment point with a dummy atom
(`*` in fragment SMILES and `R` in graph drawings). Donor assignments, where
available, use the `special` annotation status. The graph connection records the
cleavage reaction.

For interactive molecular graph visualisation in Jupyter, see [the basic usage notebook](examples/basic_usage.ipynb). The interactive viewer requires `ipycytoscape`.

## Batch processing

`fragment_csv()` reads a CSV containing molecular SMILES and writes one JSON record per molecule to a JSONL file. The default column names are `smiles` and `molecule_id`:

```python
engine = Geass(annotate=True, sim_threshold=0.32)
engine.fragment_csv(
    "input.csv",
    output="fragments.jsonl",
    smiles_column="smiles",
    id_column="molecule_id",
)
```

Use `from geass import ResultCollection` to read the resulting file. Batch processing records individual failures with `status="error"` and an error message.

## Publication materials

The [`zenodo/` directory](zenodo/) contains the analysis code and selected inputs and outputs associated with the manuscript:

- [NP Atlas analysis](zenodo/1_npatlas/npatlas_analysis.ipynb), with its scan script and compressed reference records in `zenodo/1_npatlas/` and shared inputs in `zenodo/data/`.
- [Fragmentation benchmark script](zenodo/2_benchmarks/benchmark_fragmentation.py), [analysis notebook](zenodo/2_benchmarks/benchmark_analysis.ipynb) and benchmark records in `zenodo/2_benchmarks/data/`.
- [The reaction template library](geass/resources/reactions.yml).

See [the reviewer reproduction guide](zenodo/README.md) for environment setup, analysis steps, and optional full reruns. The analysis notebooks require `scipy`, `statsmodels` and `matplotlib`, included in `environment.yml`.

## Build a release

Use the version in `pyproject.toml` for the release tag, such as `v0.1.0` for version `0.1.0`. Build from the repository root with the Geass environment active. Use a cache generated with the MRS and fingerprint code in the release commit. If you need to generate it, run the first command and let it finish before building the wheel.

```bash
python -c "from geass import Geass; Geass(annotate=True)"
python scripts/build_release.py
```

The build script verifies that the cache matches the expected matrix shape and writes a wheel with the cache bundled to `dist/`. Install the wheel in a fresh Python environment outside the checkout and confirm that `Geass(annotate=True)` loads the cache. Attach the tested wheel under **Assets** when publishing the corresponding [GitHub release](https://github.com/mattialpg/geass/releases).

## Licence

Geass is distributed under the [MIT licence](LICENSE).
