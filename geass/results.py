"""Serialisable fragmentation results and molecular graph exports."""

from dataclasses import asdict, dataclass, field
import json
from pathlib import Path

SCHEMA_VERSION = "1.1"


@dataclass
class Fragment:
    id: int
    smiles: str
    inchikey: str | None
    annotation_status: str
    reference_id: str | None
    similarity: float | None
    source_atoms: list[int] = field(default_factory=list)
    reference_role: str | None = None

    def __post_init__(self):
        if self.annotation_status == "Special" and self.reference_id:
            self.reference_role = "donor"


@dataclass
class Connection:
    source: int
    target: int
    reaction: str
    bond_atoms: list[int]


@dataclass
class FragmentationResult:
    molecule_id: str | None
    input_smiles: str
    standardized_smiles: str | None
    status: str
    fragments: list[Fragment] = field(default_factory=list)
    connections: list[Connection] = field(default_factory=list)
    metadata: dict = field(default_factory=dict)
    error: str | None = None
    schema_version: str = SCHEMA_VERSION

    def to_dict(self):
        data = asdict(self)
        data.pop("standardized_smiles")
        for fragment in data["fragments"]:
            fragment.pop("source_atoms")
            if fragment["reference_role"] is None:
                fragment.pop("reference_role")
        return data

    @classmethod
    def from_dict(cls, data):
        if data.get("schema_version") not in ("1.0", SCHEMA_VERSION):
            raise ValueError(f"Unsupported Geass result schema: {data.get('schema_version')}")
        return cls(
            molecule_id=data["molecule_id"],
            input_smiles=data["input_smiles"],
            standardized_smiles=data.get("standardized_smiles"),
            status=data["status"],
            fragments=[Fragment(**row) for row in data["fragments"]],
            connections=[Connection(**row) for row in data["connections"]],
            metadata=data["metadata"],
            error=data.get("error"),
            schema_version=SCHEMA_VERSION,
        )

    def to_json(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8") as stream:
            json.dump(self.to_dict(), stream, indent=2, ensure_ascii=False)
            stream.write("\n")

    def to_jsonl(self, path, append=False):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a" if append else "x", encoding="utf-8") as stream:
            stream.write(json.dumps(self.to_dict(), ensure_ascii=False) + "\n")

    def to_networkx(self):
        import networkx as nx

        graph = nx.MultiGraph()
        graph.graph.update(
            schema_version=self.schema_version,
            molecule_id=self.molecule_id or "",
            input_smiles=self.input_smiles,
            standardized_smiles=self.standardized_smiles or "",
            status=self.status,
        )
        for fragment in self.fragments:
            attributes = {
                "SMILES": fragment.smiles,
                "Annotation": fragment.annotation_status,
                "MUID": fragment.reference_id or "",
                "InChIKey": fragment.inchikey or "",
            }
            if fragment.similarity is not None:
                attributes["Similarity"] = fragment.similarity
            if fragment.reference_role is not None:
                attributes["Reference_role"] = fragment.reference_role
            graph.add_node(fragment.id, **attributes)

        for connection in self.connections:
            graph.add_edge(
                connection.source,
                connection.target,
                reaction=connection.reaction,
                bond_atoms=list(connection.bond_atoms),
            )
        return graph

    def to_graphml(self, path):
        import networkx as nx

        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        graph = self.to_networkx()
        for _, _, data in graph.edges(data=True):
            data["bond_atoms"] = json.dumps(data["bond_atoms"])
        # Avoid silently replacing an existing graph export.
        with path.open("xb") as stream:
            nx.write_graphml(graph, stream)


class ResultCollection:
    """Read JSONL results lazily, including individual molecule lookups."""

    def __init__(self, path):
        self.path = Path(path)

    def __iter__(self):
        with self.path.open("r", encoding="utf-8") as stream:
            for line in stream:
                if line.strip():
                    yield FragmentationResult.from_dict(json.loads(line))

    def __getitem__(self, molecule_id):
        for result in self:
            if result.molecule_id == molecule_id:
                return result
        raise KeyError(molecule_id)
