
import re
from urllib import parse

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.MolStandardize import rdMolStandardize


def reset_view(mol):
    """Reset coordinates for display."""
    Chem.Kekulize(mol)
    Chem.rdDepictor.SetPreferCoordGen(True)
    Chem.rdDepictor.Compute2DCoords(mol)
    Chem.rdDepictor.StraightenDepiction(mol)
    return mol


def mol2svg(mol):
    try:
        if mol.HasProp('Annotation_status') and mol.GetProp('Annotation_status') == 'Special':
            atoms = list(mol.GetAtoms())
            if mol.GetProp('MUID') == 'C00019':
                atom_C = next(a for a in atoms if a.GetAtomicNum() == 6)
                atom_C.SetProp("atomLabel", "RCH<sub>3</sub>")
            else:
                atom_R = next(a for a in atoms if a.GetAtomicNum() == 0)
                atom_R.SetProp('atomLabel', 'R')

        reset_view(mol)
        AllChem.Compute2DCoords(mol)

        drawer = rdMolDraw2D.MolDraw2DSVG(150, 150)
        opts = drawer.drawOptions()
        opts.bondLineWidth = 1.0
        opts.clearBackground = False
        opts.includeRadicals = False
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()

        svg_string = drawer.GetDrawingText()
        svg_string = re.sub(R"<\?xml[^>]*\?>\s*", "", svg_string, count=1)
        svg_string = re.sub(R">\s+<", "><", svg_string)
        svg_string = re.sub(R"\s+", " ", svg_string).strip()
        return 'data:image/svg+xml;charset=utf-8,' + parse.quote(svg_string, safe="")
    except Exception as exc:
        print(exc)
        return ''



def _neutralize_atoms(mol):
    """ Based on: https://baoilleach.blogspot.com/2019/12/no-charge-simple-approach-to.html"""

    # Neutralise isolated charges; preserve bonded charge pairs.
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        if charge not in (-1, 1):
            continue
        if charge == 1 and atom.GetTotalNumHs() == 0:
            continue
        if any(charge * neighbor.GetFormalCharge() < 0
               for neighbor in atom.GetNeighbors()):
            continue
        atom.SetNumExplicitHs(atom.GetTotalNumHs() - charge)
        atom.SetFormalCharge(0)
        atom.UpdatePropertyCache()

    # # Quench radicals
    # smiles = Chem.MolToSmiles(mol)
    # smiles = re.sub(R"\[[CcNnO]\d?\+?\]", lambda m: m.group(0)[1], smiles)
    # return Chem.MolFromSmiles(smiles)
    return mol

def standardize_mol(mol):
    """
    Prepare and sanitise a molecule for fragmentation.
    Keeps the largest fragment and neutralises charges if present.
    """
    try:
        # Keep largest fragment (removes salts / small components)
        cmol = rdMolStandardize.Cleanup(mol)
        
        if len(Chem.GetMolFrags(cmol)) > 1:
            cmol = rdMolStandardize.FragmentParent(cmol)

        # Neutralise if formal charges are present
        if any(a.GetFormalCharge() != 0 for a in cmol.GetAtoms()):
            cmol = _neutralize_atoms(cmol)

        return cmol
    except Exception as exc:
        print(exc)
        return mol


def create_compound_edges(result_graphs):
    compound_edges = {}
    for shared_name, rg in result_graphs.items():
        current_edges = []
        #print(shared_name)
        for edge in list(rg.edges(data=True)):
            current_kegg_id_0 = rg.nodes[edge[0]]['MU_ID']
            current_kegg_id_1 = rg.nodes[edge[1]]['MU_ID']
            if current_kegg_id_0 == 'NA':
                edge0name = get_all_NA_neighbours_names(rg, edge[0])
            else:
                edge0name = current_kegg_id_0[0] if type(current_kegg_id_0) == tuple else current_kegg_id_0
            if current_kegg_id_1 == 'NA':
                edge1name = get_all_NA_neighbours_names(rg, edge[1])
            else:
                edge1name = current_kegg_id_1[0] if type(current_kegg_id_1) == tuple else current_kegg_id_1
            current_edges.append((edge0name, edge1name, edge[2]['reaction']))
        compound_edges[shared_name] = tuple(current_edges)
    return compound_edges

def get_all_NA_neighbours_names(geass_obj, node_id):
    names = []
    # Iterate over the edges of the selecetd node
    for edge in list(geass_obj.G.edges(node_id, data=True)):
        # Only include the name of the neighbour if the reaction is unknown (notNP)
        if edge[2]['reaction'] == 'unknown':
            # Check which one of the relation members is not the selected node
            if edge[0] == node_id:
                current_neighbour = geass_obj.G.nodes[edge[1]]
            else:
                current_neighbour = geass_obj.G.nodes[edge[0]]
            # Add the name to the name list
            names.append(current_neighbour['BU_ID'][0] if type(current_neighbour['BU_ID']) == tuple else current_neighbour['BU_ID'])
    return '+'.join(names)
