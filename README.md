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
from rdkit import Chem

smiles = "CC(=O)NCC(=O)O"

# Fragment without MRS annotation.
engine = Geass(annotate=False)
molecule = Chem.MolFromSmiles(smiles)
result = engine.fragment_mol(molecule, molecule_id="example")

print(result.status)
print([fragment.smiles for fragment in result.fragments])

# Preserve fragment connectivity as a NetworkX MultiGraph.
graph = result.to_networkx()
```

Both fragment `source_atoms` and connection `bond_atoms` refer to zero-based atom indices in the original input molecule, before standardisation.

To assign MRS identifiers, instantiate `Geass(annotate=True, sim_threshold=0.32)`. The default similarity threshold is `0.32`, which is also used in the manuscript's NP Atlas analysis.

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

Use `from geass import ResultCollection` to read the resulting file. Batch processing records individual failures with `status="error"`.

## Publication materials

The [`paper_data/` directory](paper_data/) contains the analysis code and selected inputs and outputs associated with the manuscript:

- [NP Atlas analysis](paper_data/NPA_analysis/npatlas_analysis.ipynb), with the filtered input structures and NPClassifier pathway assignments under `paper_data/NPA_analysis/data/`.
- [Fragmentation benchmark script](paper_data/benchmarks/fragmentation_benchmark.py), [analysis notebook](paper_data/benchmarks/benchmark_analysis.ipynb) and stored results in `paper_data/benchmarks/results/`.
- [The reaction template library](geass/resources/reactions.yml).

The analysis notebooks require `scipy`, `statsmodels` and `matplotlib`, included in `environment.yml`. Run notebooks from within the activated environment and consult their initial cells for input and output locations.

## Licence

Geass is distributed under the [MIT licence](LICENSE).
