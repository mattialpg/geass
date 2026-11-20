"""Regenerate the molecular and variational graph data for the paper case study.

Run from the repository root:
    python zenodo/case_study/reproduce_siderophores.py

Requires installed Geass with MRS annotation enabled. The enzyme-module
assignments in the manuscript are an external, manually interpreted layer.
"""

import csv
import json
from pathlib import Path

import networkx as nx
from rdkit import Chem
from rdkit.Chem import rdFMCS

from geass import Geass, build_variational_graph


COMPOUNDS = {
    "enterobactin": "C1[C@@H](C(=O)OC[C@@H](C(=O)OC[C@@H](C(=O)O1)NC(=O)C2=C(C(=CC=C2)O)O)NC(=O)C3=C(C(=CC=C3)O)O)NC(=O)C4=C(C(=CC=C4)O)O",
    "salmochelin_s4": "C1[C@@H](C(=O)OC[C@@H](C(=O)OC[C@@H](C(=O)O1)NC(=O)C2=C(C(=CC(=C2)[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO)O)O)O)O)O)NC(=O)C4=C(C(=CC(=C4)[C@H]5[C@@H]([C@H]([C@@H]([C@H](O5)CO)O)O)O)O)O)NC(=O)C6=C(C(=CC=C6)O)O",
    "cyclic_trichrysobactin": "C1[C@@H](C(=O)OC[C@@H](C(=O)OC[C@@H](C(=O)O1)NC(=O)[C@@H](CCCCN)NC(=O)C2=C(C(=CC=C2)O)O)NC(=O)[C@@H](CCCCN)NC(=O)C3=C(C(=CC=C3)O)O)NC(=O)[C@@H](CCCCN)NC(=O)C4=C(C(=CC=C4)O)O",
    "mirubactin": "NC(=NCCC[C@@H](NC(=O)C1=C(O)C(O)=CC=C1)C(=O)N[C@H](CCCN(O)C=O)C(=O)O)NC(=O)C1=C(O)C(O)=CC=C1",
}

FAMILY = ("enterobactin", "salmochelin_s4", "cyclic_trichrysobactin")

# Interpretation from published pathway information, not assignments by Geass.
MODULE_ASSOCIATIONS = (
    ("enterobactin", "C00196", "EntB", "DHB unit"),
    ("enterobactin", "C00065", "EntF", "L-serine"),
    ("salmochelin_s4", "C00196", "EntB", "DHB unit"),
    ("salmochelin_s4", "C00065", "EntF", "L-serine"),
    ("salmochelin_s4", "C00221", "IroB", "C-glucosylation"),
    ("cyclic_trichrysobactin", "C00196", "CsbB", "DHB unit"),
    ("cyclic_trichrysobactin", "C00739", "CbsF module 1", "D-lysine spacer"),
    ("cyclic_trichrysobactin", "C00065", "CbsF module 2", "L-serine"),
)


if __name__ == "__main__":
    output = Path(__file__).resolve().parent / "results"
    output.mkdir(exist_ok=True)

    engine = Geass(annotate=True, sim_threshold=0.32)
    molecular_graphs = {}
    for name, smiles in COMPOUNDS.items():
        result = engine.fragment(smiles, molecule_id=name)
        result.to_json(output / f"{name}.json")
        result.to_graphml(output / f"{name}.graphml")
        molecular_graphs[name] = result.to_networkx()

    family_graph = build_variational_graph([
        molecular_graphs[name] for name in FAMILY
    ])
    for _, data in family_graph.nodes(data=True):
        for key, value in list(data.items()):
            if isinstance(value, (list, tuple, dict, set)):
                data[key] = json.dumps(value, sort_keys=True)
    for _, _, data in family_graph.edges(data=True):
        for key, value in list(data.items()):
            if isinstance(value, (list, tuple, dict, set)):
                data[key] = json.dumps(value, sort_keys=True)
    nx.write_graphml(family_graph, output / "siderophore_variational.graphml")

    molecules = [Chem.MolFromSmiles(COMPOUNDS[name]) for name in FAMILY]
    mcs = rdFMCS.FindMCS(molecules)
    (output / "siderophore_mcs.smarts").write_text(
        mcs.smartsString + "\n", encoding="utf-8"
    )

    with (output / "module_associations.csv").open(
        "x", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(["molecule_id", "reference_id", "enzyme_or_module", "interpretation"])
        writer.writerows(MODULE_ASSOCIATIONS)

    print(f"Case-study files written to {output}")
