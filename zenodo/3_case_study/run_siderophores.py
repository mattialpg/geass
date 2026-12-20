"""Generate Geass fragmentation records and a siderophore variational graph."""

import csv
import json
import sys
from pathlib import Path

import networkx as nx


CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_DIR.parents[1]
sys.path.insert(0, str(REPO_ROOT))

FAMILY = ("enterobactin", "salmochelin_s4", "cyclic_trichrysobactin")


def main():
    from geass import Geass, build_variational_graph

    with (CASE_DIR / "data/structures.csv").open(encoding="utf-8", newline="") as source:
        structures = {row["molecule_id"]: row["smiles"] for row in csv.DictReader(source)}
    engine = Geass(annotate=True, sim_threshold=0.32)
    results = {
        molecule_id: engine.fragment(smiles, molecule_id=molecule_id)
        for molecule_id, smiles in structures.items()
    }
    family_graphs = [results[molecule_id].to_networkx() for molecule_id in FAMILY]
    variational = nx.node_link_data(build_variational_graph(family_graphs))
    variational["molecule_ids"] = list(FAMILY)

    output = CASE_DIR / "results"
    output.mkdir(exist_ok=True)
    with (output / "fragmentation.jsonl").open("w", encoding="utf-8") as stream:
        for result in results.values():
            stream.write(json.dumps(result.to_dict(), ensure_ascii=False) + "\n")
    (output / "variational_graph.json").write_text(json.dumps(variational), encoding="utf-8")


if __name__ == "__main__":
    main()
