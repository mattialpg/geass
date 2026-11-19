# Geass

Geass uses biosynthetically informed cleavage rules to fragment natural products
into chemically complete units and represent their connectivity as molecular graphs.

## Installation

Install the package and interactive graph visualisation support from a fresh checkout:

```bash
git clone https://github.com/mattialpg/geass.git
cd geass
python -m pip install -e ".[visualisation]"
```

Alternatively, create the supplied Conda environment with `mamba env create -f
environment.yml` and activate it with `mamba activate geass`. The environment
includes JupyterLab for the [interactive tutorial](examples/basic_usage.ipynb).

The bundled `geass/resources/MRS.pkl.xz` supplies the Metabolic Reference Space.
On the first annotated run Geass builds `MRS_map4.npz`, which is reused on later
runs. Use `GEASS_DATA_DIR` to direct that cache to another writable directory.
Use `Geass(annotate=False)` to skip reference annotation and fingerprint generation.

## Individual molecules

The structured `fragment()` API accepts an RDKit molecule or a SMILES string.
It retains the parent molecule, fragment identities and annotation, atom provenance
and original connections in one `FragmentationResult`.

```python
from geass import Geass

engine = Geass(annotate=False)
result = engine.fragment("CC(=O)NCC", molecule_id="NP001")

print(result.status, len(result.fragments))
print([(unit.id, unit.smiles) for unit in result.fragments])

graph = result.to_networkx()
result.to_json("result.json")
result.to_graphml("molecular_graph.graphml")
```

GraphML is generated from the canonical result rather than maintained separately.
The in-memory graph is a NetworkX `MultiGraph` to retain parallel connections.

## Process a CSV

Input files must have a `smiles` column and may include a `molecule_id` column:

```csv
molecule_id,smiles
NP001,CC(=O)NCC
NP002,CC
NP003,CCOC(=O)CC
```

```python
from geass import Geass, load_results

engine = Geass(annotate=False)
engine.fragment_csv("molecules.csv", output="results/fragmentation.jsonl")

results = load_results("results/fragmentation.jsonl")
result = results["NP001"]
graph = result.to_networkx()
```

This produces `results/fragmentation.jsonl`, one complete JSON object per input
row, and `results/fragmentation_summary.csv`, one summary row per input. Invalid
SMILES and per-molecule execution failures receive `status="error"` records, while
valid molecules without recognised cleavage sites receive `status="intact"`.

If the CSV has no `molecule_id`, identifiers are generated as `row_000001`,
`row_000002` and so on. Duplicate identifiers raise an error. `load_results()`
iterates lazily or scans the JSONL file for a requested molecule ID, without
loading all graphs into memory.

## Result contract

The versioned schema (`schema_version="1.0"`) contains:

- `molecule_id`, `input_smiles`, `standardized_smiles` and `status`.
- `fragments` with local integer IDs, SMILES, InChIKey, annotation status,
  reference ID, similarity score and `source_atoms` indices in the standardised parent.
- `connections` with source/target fragment IDs, cleavage reaction names and
  original `bond_atoms` indices.
- `metadata` with Geass version, annotation settings and a SHA-256 digest of
  the reaction rule file.
- `error` for failed records.

Statuses are `fragmented`, `intact` or `error`. Annotation statuses are
`Direct`, `Similarity`, `Special`, `None` or `not_run`.

JSON is the canonical single-molecule export and JSONL is its batch equivalent.
GraphML is a derived export. Existing `get_fragments()`,
`create_molecular_graph()` and `show_molecular_graph()` methods remain available.

Output files are **not overwritten**. Choose a new output path to export again.

## Repository layout

- `geass/`: fragmentation, annotation, molecular and variational graph code.
- `geass/resources/`: curated reaction rules and compressed MRS.
- `examples/`: the [Jupyter tutorial](examples/basic_usage.ipynb).
- `tests/`: result-contract and batch-processing regression tests.
- `zenodo/`: staged publication analyses and data, not yet a Zenodo deposit.

To run the new regression tests, install `pytest` and execute
`python -m pytest -q tests/`.
