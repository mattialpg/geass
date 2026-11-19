"""Biosynthetically informed molecular fragmentation."""

from hashlib import sha256
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from rdkit import Chem

from . import utils
from .fragmenter import FragmentationEngine
from .annotator import AnnotationEngine
from . import molecular_graph
from .results import Connection, Fragment, FragmentationResult


class NoBreakableBondError(ValueError):
    pass


class Geass:
    _resources_loaded = False

    @classmethod
    def initialize_resources(cls):
        if cls._resources_loaded:
            return
        AnnotationEngine.load_resources()
        cls._resources_loaded = True

    def __init__(self, annotate=True, sim_threshold=0.35,
                 verbose=False, as_dict=False):
        self.annotate = annotate
        self.sim_threshold = sim_threshold
        self.verbose = verbose
        self.as_dict = as_dict
        self.mol = None
        self.standardized_smiles = None
        self.bonds_to_break = {}
        self.frag_mols = []
        self.atom_frag = {}

        if self.annotate:
            self.initialize_resources()
        self.annotator = AnnotationEngine()
        self.fragmenter = FragmentationEngine(Path(__file__).resolve().parent,
                                              verbose=verbose)

    def get_fragments(self, query_mol, as_smiles=False):
        """Return RDKit fragments (or legacy SMILES/dictionary output)."""
        if query_mol is None:
            raise ValueError("Input molecule is None")
        self.mol = None
        self.standardized_smiles = None
        self.bonds_to_break.clear()
        self.frag_mols.clear()
        self.atom_frag.clear()

        self.mol = utils.standardize_mol(Chem.Mol(query_mol))
        self.standardized_smiles = Chem.MolToSmiles(
            self.mol, canonical=True, isomericSmiles=True
        )
        self.bonds_to_break = self.fragmenter.get_bonds_to_break(self.mol)
        note = None
        if self.bonds_to_break:
            self.frag_mols, self.atom_frag = self.fragmenter.fragment_molecule(self.mol)
        else:
            self.frag_mols = [self.mol]
            note = "No breakable bonds found"

        frag_dicts = []
        for frag_mol in self.frag_mols:
            if self.annotate:
                properties = self.annotator.annotate_fragment(
                    frag_mol, self.sim_threshold
                )
            else:
                smiles = Chem.MolToSmiles(frag_mol, canonical=True,
                                          isomericSmiles=True)
                inchikey = Chem.MolToInchiKey(frag_mol) if "*" not in smiles else ""
                properties = {
                    "ISOSMILES": smiles,
                    "InChIKey": inchikey,
                    "MUID": inchikey,
                    "isNP": "",
                    "Annotation_status": "not_run",
                    "Similarity": "",
                }
            properties["Note"] = note
            for key, value in properties.items():
                if value is not None:
                    frag_mol.SetProp(key, str(value))
            frag_dicts.append(properties)

        if self.as_dict:
            return frag_dicts
        if as_smiles:
            return [Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
                    for mol in self.frag_mols]
        return self.frag_mols

    def fragment(self, molecule, molecule_id=None):
        """Fragment a molecule and return a serialisable, graph-ready result."""
        if isinstance(molecule, str):
            input_smiles = molecule.strip()
            mol = Chem.MolFromSmiles(input_smiles) if input_smiles else None
            if mol is None:
                raise ValueError(f"Invalid input SMILES: {input_smiles!r}")
        elif isinstance(molecule, Chem.Mol):
            mol = molecule
            input_smiles = Chem.MolToSmiles(mol, canonical=True,
                                            isomericSmiles=True)
        else:
            raise TypeError("molecule must be a SMILES string or RDKit Mol")

        self.get_fragments(mol)

        fragments = []
        for idx, mol in enumerate(self.frag_mols):
            smiles = mol.GetProp("ISOSMILES")
            annotation_status = (mol.GetProp("Annotation_status")
                                 if self.annotate else "not_run")
            reference_id = (mol.GetProp("MUID")
                            if annotation_status in ("Direct", "Similarity", "Special")
                            else None)
            similarity = (float(mol.GetProp("Similarity"))
                          if self.annotate and mol.HasProp("Similarity") else None)
            inchikey = mol.GetProp("InChIKey") if mol.HasProp("InChIKey") else ""
            source_atoms = sorted(atom for atom, fragment_id in self.atom_frag.items()
                                  if fragment_id == idx)
            if len(self.frag_mols) == 1 and not self.atom_frag:
                source_atoms = list(range(self.mol.GetNumAtoms()))

            fragments.append(Fragment(
                id=idx, smiles=smiles, inchikey=inchikey or None,
                annotation_status=annotation_status,
                reference_id=reference_id or None,
                similarity=similarity, source_atoms=source_atoms,
            ))

        connections = []
        seen_bonds = set()
        for bond, reaction in self.bonds_to_break.items():
            if len(bond) < 2 or bond[0] not in self.atom_frag or bond[1] not in self.atom_frag:
                continue
            source, target = self.atom_frag[bond[0]], self.atom_frag[bond[1]]
            if source == target:
                continue
            atom_pair = tuple(sorted(bond[:2]))
            if atom_pair in seen_bonds:
                continue
            seen_bonds.add(atom_pair)
            connections.append(Connection(
                source=source, target=target,
                reaction=reaction, bond_atoms=list(bond[:2]),
            ))

        try:
            geass_version = version("geass")
        except PackageNotFoundError:
            geass_version = "unknown"
        reaction_path = Path(__file__).resolve().parent / "resources/reactions.yml"
        metadata = {
            "geass_version": geass_version,
            "annotated": self.annotate,
            "fingerprint": "map4" if self.annotate else None,
            "similarity_threshold": self.sim_threshold if self.annotate else None,
            "reaction_rules_sha256": sha256(reaction_path.read_bytes()).hexdigest(),
        }
        return FragmentationResult(
            molecule_id=str(molecule_id) if molecule_id is not None else None,
            input_smiles=input_smiles,
            standardized_smiles=self.standardized_smiles,
            status="fragmented" if len(fragments) > 1 or connections else "intact",
            fragments=fragments, connections=connections, metadata=metadata,
        )

    def fragment_csv(self, csv_path, output, smiles_column="smiles",
                     id_column="molecule_id"):
        """Stream a CSV to JSONL and a one-row-per-molecule summary CSV."""
        from .batch import fragment_csv
        return fragment_csv(self, csv_path, output, smiles_column, id_column)

    def create_molecular_graph(self, img=True):
        return molecular_graph.create_molecular_graph(self, img)

    def show_molecular_graph(self, G=None):
        return molecular_graph.show_molecular_graph(self, G)
