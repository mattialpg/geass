# Geass

Geass fragments natural-product molecular structures using curated, biosynthetically informed reaction templates. It represents the resulting structural units as molecular graphs and optionally annotates them against the Metabolic Reference Space (MRS) using exact InChIKey matching and MAP4 similarity.

## Installation

Python 3.10 or later is required. The recommended installation uses [Miniforge](https://github.com/conda-forge/miniforge) and the supplied Conda environment. From the repository root:

```bash
mamba env create -f environment.yml
mamba activate geass
```

The environment installs Geass in editable mode with `pip install -e .`. The repository now includes the `pyproject.toml` required for that installation. Alternatively, install the package and its optional analysis dependencies in an existing compatible Python environment with `python -m pip install -e ".[analysis]"`.

The package includes `geass/resources/reactions.yml` and `geass/resources/MRS.pkl.xz`. On the first **annotated** run, Geass builds `geass/resources/MRS_map4_minhash.npz` from the supplied MRS if that cache is absent. The installation must allow writing to this directory for initial cache generation. Subsequent runs reuse the cache. Fragmentation with `annotate=False` does not require the annotation resources to be initialised.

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
available, use the `Special` annotation status and carry `reference_role: donor`
in serialised results. The graph connection records the cleavage reaction.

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
- [Fragmentation benchmark script](zenodo/2_benchmarks/benchmark_fragmentation.py), [analysis notebook](zenodo/2_benchmarks/benchmark_analysis.ipynb) and original records in `zenodo/2_benchmarks/reference/`.
- [The reaction template library](geass/resources/reactions.yml).

See [the reviewer reproduction guide](zenodo/README.md) for environment setup, analysis steps, and optional full reruns. The analysis notebooks require `scipy`, `statsmodels` and `matplotlib`, included in `environment.yml`.

## Licence

Geass is distributed under the [MIT licence](LICENSE).
