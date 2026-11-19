# Geass

Geass applies biosynthetically informed cleavage rules to natural product structures and represents the resulting units as annotated molecular graphs.

## Installation

```bash
python -m pip install -e .
```

The core fragmentation workflow can run without annotation databases:

```python
from rdkit import Chem
from geass import Geass

engine = Geass(annotate=False)
fragments = engine.get_fragments(Chem.MolFromSmiles("CC(=O)NCC"), as_smiles=True)
print(fragments)
```

For reference-based annotation, the engine additionally requires the generated `MUDB.pkl` and `MUDB_map4.npz` (or `MUDB_atompair.npz`) files. Set `GEASS_DATA_DIR` to their directory. These generated resources are not currently tracked and are **not included** in the staged archive. Database preparation is documented within `zenodo/`.

## Repository layout

* `geass/`: core fragmentation, annotation and graph code, including `resources/reactions.yml`.
* `tests/`: core regression tests.
* `examples/`: [interactive Geass tutorial](examples/basic_usage.ipynb) covering fragmentation and molecular graph visualisation.
* `zenodo/`: publication data, historical research notebooks, benchmarks and figure materials, staged for a future Zenodo deposit.

The `zenodo/` directory is presently a work-in-progress archive within Git, **not** a published Zenodo record. See [archive notes](zenodo/README.md).

The legacy `from new_geass import Geass` import remains supported by a compatibility module during this transition.
