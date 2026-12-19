import networkx as nx
from rdkit import Chem

from .utils import mol2svg


def create_molecular_graph(engine, img=True):
    graph = nx.Graph()

    for node_id, fragment in enumerate(engine.frag_mols):
        node_data = {
            'SMILES': fragment.GetProp('ISOSMILES'),
            'MUID': fragment.GetProp('MUID'),
            'Similarity': float(fragment.GetProp('Similarity') or 0)
                if fragment.HasProp('Similarity') else 0.0,
            'Annotation': fragment.GetProp('Annotation_status')
                if fragment.HasProp('Annotation_status') else '',
            'isNP': fragment.GetProp('isNP')
                if fragment.HasProp('isNP') else '',
        }
        if img:
            node_data['img'] = mol2svg(fragment)
        if fragment.HasProp("Reference_role"):
            node_data["Reference_role"] = fragment.GetProp("Reference_role")
        graph.add_node(node_id, **node_data)

    for bond, reaction in engine.bonds_to_break.items():
        if bond[0] in engine.atom_frag and bond[1] in engine.atom_frag:
            node_a = engine.atom_frag[bond[0]]
            node_b = engine.atom_frag[bond[1]]
            graph.add_edge(node_a, node_b, reaction=reaction)

    return graph


def show_molecular_graph(engine, graph=None):
    if graph is None:
        graph = create_molecular_graph(engine)
    for _, data in graph.nodes(data=True):
        if not data.get('img'):
            legacy_methyl = data.get("Annotation") == "Special" and data.get("MUID") == "C00019"
            data['img'] = mol2svg(Chem.MolFromSmiles(data['SMILES']), legacy_methyl=legacy_methyl)

    from ipycytoscape import CytoscapeWidget

    cyto = CytoscapeWidget()
    cyto.layout.height = '600px'
    cyto.layout.width = '1400px'
    cyto.set_layout(name='cola', nodeSpacing=20, avoidOverlap=True,
                    padding=50, maxSimulationTime=6000)
    cyto.graph.add_graph_from_networkx(graph)

    for node in cyto.graph.nodes:
        node.data['label'] = node.data.get('MUID', '')

    cyto.set_style([
        {
            'selector': 'node',
            'css': {
                'content': 'data(MUID)',
                'width': 50,
                'height': 50,
                'border-width': 1.5,
                'border-color': '#989898',
                'background-color': '#FFFFFF',
                'background-width': '80%',
                'background-height': '80%',
                'background-image': 'data(img)',
                'font-family': 'helvetica',
                'font-size': '10px',
                'text-margin-y': '8px',
                'text-halign': 'center',
                'text-valign': 'bottom',
                'text-background-color': '#FFFFFF',
                'text-background-shape': 'roundrectangle',
                'text-background-opacity': 1,
                'text-background-padding': 2,
            }
        },
        {
            'selector': "node[Similarity > 0.99]",
            'css': {'border-color': '#009b73'}
        },
        {
            'selector': "node[Similarity >= 0.01][Similarity <= 0.99]",
            'css': {'border-color': '#ffc32d'}
        },
        {
            'selector': "node[Annotation = 'None']",
            'css': {'border-color': '#d10808'}
        },
        {
            'selector': "node[Annotation = 'Special']",
            'css': {'border-color': '#009b73'}
        },
        {
            'selector': "node[is_support = 'Yes']",
            'css': {'border-color': '#0a59c1'}
        },
        {
            'selector': 'edge',
            'css': {
                'curve-style': 'bezier',
                'line-color': '#009b73',
                'width': 1.5,
                'label': 'data(reaction)',
                'font-family': 'helvetica',
                'font-size': '10px',
                'text-valign': 'center',
                'text-background-color': '#ffffff',
                'text-background-shape': 'roundrectangle',
                'text-background-opacity': 1,
                'text-background-padding': 2,
            }
        },
        {
            'selector': "edge[reaction = '']",
            'css': {'line-color': '#d10808'}
        }
    ])
    return cyto
