"""Basic fragmentation without external reference databases."""

from rdkit import Chem

from geass import Geass

molecule = Chem.MolFromSmiles("CC(=O)NCC")
engine = Geass(annotate=False)
fragments = engine.get_fragments(molecule, as_smiles=True)
print(fragments)
