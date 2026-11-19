import os, sys
workdir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(workdir)

from rdkit import Chem
from . import utils

from .fragmenter import FragmentationEngine
from .annotator import AnnotationEngine
from . import molecular_graph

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
        self.bonds_to_break = {}
        self.frag_mols = []
        self.atom_frag = {}

        # Initialise engines
        if self.annotate:
            self.initialize_resources()
        self.annotator = AnnotationEngine()
        self.fragmenter = FragmentationEngine(workdir)


    def get_fragments(self, query_mol, as_smiles=False):
        """
        Fragment a molecule into potential metabolic units (MUs).
        Cleans, fragments, deduplicates, and classifies fragments.
        """
        # Reset transient state for a new molecule
        self.mol = None
        self.bonds_to_break.clear()
        self.frag_mols.clear()
        self.atom_frag.clear()

        try:
            # Prepare molecule
            self.mol = utils.standardize_mol(Chem.Mol(query_mol))

            # Determine which reaction applies
            self.bonds_to_break = self.fragmenter.get_bonds_to_break(self.mol)
            
            # Run fragmentation
            note = None
            if self.bonds_to_break:
                self.frag_mols, self.atom_frag = self.fragmenter.fragment_molecule(self.mol)
            else:
                self.frag_mols = [self.mol]
                note = "No breakable bonds found"

            # Annotate
            frag_dicts = []
            for frag_mol in self.frag_mols:
                if self.annotate:
                    frag_props = self.annotator.annotate_fragment(frag_mol, self.sim_threshold)
                else:
                    frag_props = {
                        "ISOSMILES": Chem.MolToSmiles(frag_mol, canonical=True, isomericSmiles=True),
                        "InChIKey": Chem.MolToInchiKey(frag_mol),
                        "MUID": Chem.MolToInchiKey(frag_mol),
                        "isNP": "",
                        "Annotation": "",
                        "Similarity": "0.0",
                    }
                frag_props['Note'] = note

                if self.as_dict:
                    frag_dicts.append(frag_props)
                    continue
                
                for key, value in frag_props.items():
                    frag_mol.SetProp(key, str(value))

            if self.as_dict:
                return frag_dicts
            if as_smiles:
                return [Chem.MolToSmiles(m, canonical=True, isomericSmiles=True) for m in self.frag_mols]
            return self.frag_mols

        except Exception as e:
            self.bonds_to_break.clear()
            self.atom_frag.clear()
            if self.mol is None:
                return []

            frag_mol = Chem.Mol(self.mol)
            frag_dict = None
            if self.annotate:
                frag_dict = self.annotator.annotate_fragment(frag_mol, self.sim_threshold)
            else:
                frag_dict = {
                    "ISOSMILES": Chem.MolToSmiles(frag_mol, canonical=True, isomericSmiles=True),
                    "InChIKey": Chem.MolToInchiKey(frag_mol),
                    "MUID": Chem.MolToInchiKey(frag_mol),
                    "isNP": "",
                    "Annotation": "",
                    "Similarity": "0.0",
                }

            if self.as_dict:
                return [frag_dict]

            for key, value in frag_dict.items():
                frag_mol.SetProp(key, str(value))
            self.frag_mols = [frag_mol]

            if as_smiles:
                return [Chem.MolToSmiles(frag_mol, canonical=True, isomericSmiles=True)]
            return self.frag_mols


    def create_molecular_graph(self, img=True):
        return molecular_graph.create_molecular_graph(self, img)

    def show_molecular_graph(self, G=None):
        return molecular_graph.show_molecular_graph(self, G)
