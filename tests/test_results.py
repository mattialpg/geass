import csv
import json

import networkx as nx
import pytest
from rdkit import Chem

from geass import Geass, FragmentationResult, load_results
from geass.results import Connection, Fragment


def test_fragmentation_result_and_provenance(tmp_path):
    engine = Geass(annotate=False)
    result = engine.fragment("CC(=O)NCC(=O)NCC", molecule_id="NP001")
    assert result.status == "fragmented"
    assert len(result.fragments) == 3
    assert len(result.connections) == 2
    assert set(sum([f.source_atoms for f in result.fragments], [])) == set(range(10))
    assert all(f.annotation_status == "not_run" for f in result.fragments)
    assert all(f.reference_id is None and f.similarity is None for f in result.fragments)
    assert all(c.reaction == "amide" for c in result.connections)
    assert all(len(c.bond_atoms) == 2 for c in result.connections)
    assert result.metadata["reaction_rules_sha256"]
    assert result.standardized_smiles == Chem.MolToSmiles(
        Chem.MolFromSmiles("CC(=O)NCC(=O)NCC")
    )

    path = tmp_path / "result.json"
    result.to_json(path)
    restored = FragmentationResult.from_dict(json.loads(path.read_text()))
    assert restored == result
    with pytest.raises(FileExistsError):
        result.to_json(path)

    graph = result.to_networkx()
    assert isinstance(graph, nx.MultiGraph)
    assert graph.number_of_nodes() == 3
    assert graph.number_of_edges() == 2
    assert {attr["reaction"] for _, _, attr in graph.edges(data=True)} == {"amide"}
    assert all(isinstance(a["bond_atoms"], list) for _, _, a in graph.edges(data=True))
    path = tmp_path / "graph.graphml"
    result.to_graphml(path)
    read_graph = nx.read_graphml(path)
    assert read_graph.number_of_nodes() == 3
    assert read_graph.number_of_edges() == 2
    assert all(isinstance(attr["bond_atoms"], str) for _, _, attr in read_graph.edges(data=True))


def test_intact_and_legacy_modes():
    engine = Geass(annotate=False, as_dict=True)
    result = engine.fragment("CC", molecule_id="simple")
    assert result.status == "intact"
    assert len(result.fragments) == 1
    assert result.fragments[0].source_atoms == [0, 1]
    assert not result.connections
    assert engine.create_molecular_graph(img=False) is not None
    assert engine.get_fragments(Chem.MolFromSmiles("CC"))[0]["ISOSMILES"] == "CC"

    for bad in ["", "not a SMILES", None, 99]:
        with pytest.raises((ValueError, TypeError)):
            engine.fragment(bad)


def test_batch_csv_and_lazy_reading(tmp_path):
    engine = Geass(annotate=False)
    csv_path = tmp_path / "molecules.csv"
    csv_path.write_text(
        "molecule_id,smiles\nNP001,CC(=O)NCC\nNP002,CC\nNP003,invalid\nNP004,\n",
        encoding="utf-8",
    )
    out, summary = engine.fragment_csv(csv_path, tmp_path / "results.jsonl")
    assert out.exists() and summary.exists()
    assert len(out.read_text().splitlines()) == 4
    results = load_results(out)
    assert results["NP001"].status == "fragmented"
    assert results["NP002"].status == "intact"
    assert results["NP003"].status == "error"
    assert results["NP004"].status == "error"
    assert all(r.molecule_id for r in results)
    with pytest.raises(KeyError):
        _ = results["missing"]
    with summary.open() as stream:
        rows = list(csv.DictReader(stream))
    assert [r["status"] for r in rows] == ["fragmented", "intact", "error", "error"]
    assert rows[0]["n_fragments"] == "2"
    assert rows[2]["n_fragments"] == ""
    with pytest.raises(FileExistsError):
        engine.fragment_csv(csv_path, out)


def test_auto_ids_and_duplicate_ids(tmp_path):
    engine = Geass(annotate=False)
    csv_path = tmp_path / "noids.csv"
    csv_path.write_text("smiles\nCC\nC\n")
    out, _ = engine.fragment_csv(csv_path, tmp_path / "noids.jsonl")
    assert [row.molecule_id for row in load_results(out)] == ["row_000001", "row_000002"]

    dup_path = tmp_path / "duplicates.csv"
    dup_path.write_text("molecule_id,smiles\nNP001,CC\nNP001,CC\n")
    with pytest.raises(ValueError, match="Duplicate"):
        engine.fragment_csv(dup_path, tmp_path / "duplicates.jsonl")


def test_parallel_connections_preserved(tmp_path):
    result = FragmentationResult(
        molecule_id="multi", input_smiles="C1CC1", standardized_smiles="C1CC1",
        status="fragmented",
        fragments=[
            Fragment(id=0, smiles="CC", inchikey=None, annotation_status="not_run",
                     reference_id=None, similarity=None),
            Fragment(id=1, smiles="C", inchikey=None, annotation_status="not_run",
                     reference_id=None, similarity=None),
        ],
        connections=[
            Connection(source=0, target=1, reaction="a", bond_atoms=[0, 1]),
            Connection(source=0, target=1, reaction="b", bond_atoms=[1, 2]),
        ],
    )
    assert result.to_networkx().number_of_edges() == 2
    path = tmp_path / "parallel.graphml"
    result.to_graphml(path)
    assert nx.read_graphml(path).number_of_edges() == 2
