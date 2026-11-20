# Catecholate siderophore case study

Run `python zenodo/case_study/reproduce_siderophores.py` after installing Geass.

The script contains the four SMILES used in the manuscript: enterobactin,
salmochelin S4, cyclic trichrysobactin and mirubactin. It exports Geass's
per-compound structured JSON and GraphML files using `sim_threshold=0.32`,
a variational graph for the first three compounds and an RDKit MCS SMARTS
for the same three structures.

The enzyme-module correspondence is a **manually assigned interpretation**
from published pathway information. The `module_associations.csv` output
records those associations but does not claim that Geass predicts enzymes
or assembly-line modules. Publication figures may require manual layout.
Run outputs are not bundled until checked against the manuscript.
