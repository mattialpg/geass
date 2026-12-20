"""Generate the computational inputs for the siderophore case study."""

import csv
import json
import sys
from contextlib import closing
from importlib import import_module
from pathlib import Path

import networkx as nx
from rdkit import Chem
from rdkit.Chem import BRICS, rdFMCS


CASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_DIR.parents[1]
sys.path.insert(0, str(REPO_ROOT))

FAMILY = ("enterobactin", "salmochelin_s4", "cyclic_trichrysobactin")


def main():
    from geass import Geass, build_variational_graph
    metdis_runner = import_module("zenodo.2_benchmarks.benchmark_fragmentation").MetDisRunner

    with (CASE_DIR / "structures.csv").open(encoding="utf-8", newline="") as source:
        structures = {row["molecule_id"]: row["smiles"] for row in csv.DictReader(source)}
    engine = Geass(annotate=True, sim_threshold=0.32)
    records, graphs, molecules = [], {}, {}
    with closing(metdis_runner(time_limit=300)) as metdis:
        for molecule_id, smiles in structures.items():
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid structure for {molecule_id}")
            result = engine.fragment(smiles, molecule_id=molecule_id)
            brics = Chem.GetMolFrags(BRICS.BreakBRICSBonds(mol), asMols=True)
            metdis_fragments, runtime_s, error = metdis.run(smiles)
            records.append({
                "molecule_id": molecule_id,
                "geass": result.to_dict(),
                "brics_fragments": [Chem.MolToSmiles(fragment) for fragment in brics],
                "metdis_fragments": metdis_fragments,
                "metdis_runtime_s": runtime_s,
                "metdis_error": error or None,
            })
            graphs[molecule_id] = result.to_networkx()
            molecules[molecule_id] = mol

    output = CASE_DIR / "results"
    output.mkdir(exist_ok=True)
    with (output / "fragmentation.jsonl").open("w", encoding="utf-8") as stream:
        for record in records:
            stream.write(json.dumps(record) + "\n")
    variational = nx.node_link_data(build_variational_graph([graphs[name] for name in FAMILY]))
    variational["molecule_ids"] = list(FAMILY)
    (output / "variational_graph.json").write_text(json.dumps(variational), encoding="utf-8")
    mcs = rdFMCS.FindMCS([molecules[name] for name in FAMILY])
    (output / "mcs.smarts").write_text(mcs.smartsString + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
