"""Generate the fragmentation comparison and maximum common substructure."""

import argparse
import csv
import json
from contextlib import closing
from importlib import import_module

from rdkit import Chem
from rdkit.Chem import BRICS, rdFMCS

from run_siderophores import CASE_DIR, FAMILY
from geass import ResultCollection


METADIS_TIME_LIMIT_S = 300


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mcs-only", action="store_true", help="Write only the maximum common substructure.")
    args = parser.parse_args()

    with (CASE_DIR / "data/structures.csv").open(encoding="utf-8", newline="") as source:
        structures = {row["molecule_id"]: row["smiles"] for row in csv.DictReader(source)}
    molecules = {molecule_id: Chem.MolFromSmiles(smiles) for molecule_id, smiles in structures.items()}
    for molecule_id, molecule in molecules.items():
        if molecule is None:
            raise ValueError(f"Invalid structure for {molecule_id}")

    output = CASE_DIR / "results"
    output.mkdir(exist_ok=True)
    mcs = rdFMCS.FindMCS([molecules[molecule_id] for molecule_id in FAMILY])
    (output / "mcs.smarts").write_text(mcs.smartsString + "\n", encoding="utf-8")
    if args.mcs_only:
        return

    geass_path = output / "fragmentation.jsonl"
    if not geass_path.is_file():
        raise FileNotFoundError(f"Run run_siderophores.py first to generate {geass_path.name}")
    geass_results = {result.molecule_id: result for result in ResultCollection(geass_path)}
    metdis_runner = import_module("zenodo.2_benchmarks.benchmark_fragmentation").MetDisRunner
    records = []
    with closing(metdis_runner(time_limit=METADIS_TIME_LIMIT_S)) as metdis:
        for molecule_id, molecule in molecules.items():
            print(f"Comparing fragmentation for {molecule_id}", flush=True)
            brics = Chem.GetMolFrags(BRICS.BreakBRICSBonds(molecule), asMols=True)
            metdis_fragments, runtime_s, error = metdis.run(structures[molecule_id])
            records.append({
                "molecule_id": molecule_id,
                "geass_fragments": [fragment.smiles for fragment in geass_results[molecule_id].fragments],
                "brics_fragments": [Chem.MolToSmiles(fragment) for fragment in brics],
                "metdis_fragments": metdis_fragments,
                "metdis_runtime_s": runtime_s,
                "metdis_error": error or None,
            })

    with (output / "fragmentation_comparison.jsonl").open("w", encoding="utf-8") as stream:
        for record in records:
            stream.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
