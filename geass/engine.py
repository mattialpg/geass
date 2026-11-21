"""Biosynthetically informed molecular fragmentation."""

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor
rdDepictor.SetPreferCoordGen(True)

from . import utils
from .fragmenter import FragmentationEngine
from .annotator import AnnotationEngine
from .results import Connection, Fragment, FragmentationResult


class Geass:
    _resources_loaded = False

    @classmethod
    def initialize_resources(cls):
        if cls._resources_loaded:
            return
        AnnotationEngine.load_resources()
        cls._resources_loaded = True

    def __init__(self, annotate=True, sim_threshold=0.32,
                 verbose=False, as_dict=False):
        self.annotate = annotate
        self.sim_threshold = sim_threshold
        self.verbose = verbose
        self.as_dict = as_dict
        self.mol = None
        self.bonds_to_break = {}
        self.frag_mols = []
        self.atom_frag = {}
        self.source_atom_indices = []

        if self.annotate:
            self.initialize_resources()
        self.annotator = AnnotationEngine()
        self.fragmenter = FragmentationEngine(
            Path(__file__).resolve().parent, verbose=verbose)


    def get_fragments(self, query_mol, as_smiles=False):
        if query_mol is None:
            raise ValueError("Input molecule is None")
        self.mol = None
        self.bonds_to_break.clear()
        self.frag_mols.clear()
        self.atom_frag.clear()
        self.source_atom_indices.clear()

        mol = Chem.Mol(query_mol)
        for atom in mol.GetAtoms():
            atom.SetIntProp("_geass_source_idx", atom.GetIdx())
        self.mol = utils.standardize_mol(mol)
        for atom in self.mol.GetAtoms():
            if not atom.HasProp("_geass_source_idx"):
                raise ValueError("Standardization lost source atom indices")
            self.source_atom_indices.append(atom.GetIntProp("_geass_source_idx"))
            atom.ClearProp("_geass_source_idx")
        if len(set(self.source_atom_indices)) != len(self.source_atom_indices):
            raise ValueError("Standardization duplicated source atom indices")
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
                    frag_mol, self.sim_threshold)
            else:
                smiles = Chem.MolToSmiles(frag_mol, canonical=True, isomericSmiles=True)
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

    def fragment_mol(self, query_mol, molecule_id=None):
        if not isinstance(query_mol, Chem.Mol):
            raise TypeError("query_mol must be an RDKit Mol")
        input_smiles = Chem.MolToSmiles(query_mol, canonical=True,
                                        isomericSmiles=True)

        self.get_fragments(query_mol)

        fragments = []
        for idx, mol in enumerate(self.frag_mols):
            smiles = mol.GetProp("ISOSMILES")
            annotation_status = (mol.GetProp("Annotation_status") if self.annotate else "not_run")
            reference_id = (mol.GetProp("MUID")
                            if annotation_status in ("Direct", "Similarity", "Special")
                            else None)
            similarity = (float(mol.GetProp("Similarity"))
                          if self.annotate and mol.HasProp("Similarity") else None)
            inchikey = mol.GetProp("InChIKey") if mol.HasProp("InChIKey") else ""
            source_atoms = sorted(self.source_atom_indices[atom]
                                  for atom, fragment_id in self.atom_frag.items()
                                  if fragment_id == idx)
            if len(self.frag_mols) == 1 and not self.atom_frag:
                source_atoms = sorted(self.source_atom_indices)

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
                reaction=reaction,
                bond_atoms=[self.source_atom_indices[atom] for atom in bond[:2]],
            ))

        return FragmentationResult(
            molecule_id=str(molecule_id) if molecule_id is not None else None,
            input_smiles=input_smiles,
            status="fragmented" if len(fragments) > 1 or connections else "intact",
            fragments=fragments, connections=connections,
        )

    def fragment_csv(self, csv_path, output, smiles_column="smiles", id_column="molecule_id"):
        from .batch import fragment_csv
        return fragment_csv(self, csv_path, output, smiles_column, id_column)

    def show_molecular_graph(self, graph):
        from . import molecular_graph
        return molecular_graph.show_molecular_graph(graph)
