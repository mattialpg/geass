from rdkit import Chem
from ipycytoscape import CytoscapeWidget
from ipywidgets import Button, HBox, HTML, Layout, VBox
from .utils import mol2svg


def show_molecular_graph(graph):
    graph = graph.copy()
    for _, data in graph.nodes(data=True):
        if not data.get('img'):
            data['img'] = mol2svg(Chem.MolFromSmiles(data['SMILES']))

    cyto = CytoscapeWidget()
    cyto.layout.height = '600px'
    cyto.layout.width = '0px'
    cyto.layout.flex = '1 1 0%'
    cyto.layout.min_width = '0'
    cyto.layout.overflow = 'hidden'
    cyto.user_zooming_enabled = False
    cyto.set_layout(name='cola', nodeSpacing=20, avoidOverlap=True,
                    padding=20, maxSimulationTime=6000, fit=True)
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
                'text-background-color': "#DADFE4",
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
                'text-background-color': "#DFE4E9",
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

    zoom_out = Button(icon="search-minus", tooltip="Zoom out")
    zoom_in = Button(icon="search-plus", tooltip="Zoom in")
    for button in (zoom_out, zoom_in):
        button.add_class("geass-zoom-button")
        button.layout = Layout(width="36px", height="36px", padding="0")
        button.style.button_color = "#D3D3D3"
        button.style.text_color = "#000000"
        button.style.font_size = "18px"

    zoom_level = 1.0

    def change_zoom(factor):
        nonlocal zoom_level
        zoom_level = min(cyto.max_zoom, max(cyto.min_zoom, zoom_level * factor))
        cyto.set_layout(name="preset", fit=False, zoom=zoom_level)
        cyto.relayout()

    zoom_out.on_click(lambda _: change_zoom(0.8))
    zoom_in.on_click(lambda _: change_zoom(1.25))
    zoom_in.layout.margin = "0 0 6px 0"
    controls = VBox(
        [zoom_in, zoom_out],
        layout=Layout(
            width="48px", flex="0 0 48px", align_items="center",
            justify_content="flex-end", padding="0 12px 12px 0",
        ),
    )
    button_css = HTML(
        "<style>"
        ".geass-molecular-graph, .geass-molecular-graph * {"
        "box-sizing: border-box; scrollbar-width: none; -ms-overflow-style: none; }"
        ".geass-molecular-graph { width: 100%; overflow: hidden !important; }"
        ".geass-molecular-graph::-webkit-scrollbar, "
        ".geass-molecular-graph *::-webkit-scrollbar { display: none; }"
        ".geass-zoom-button { border-radius: 8px !important; }"
        "</style>",
        layout=Layout(position="absolute", width="0px", height="0px"),
    )
    widget = HBox(
        [button_css, cyto, controls],
        layout=Layout(width="100%", height="600px", min_width="0",
                      align_items="stretch", overflow="hidden"),
    )
    widget.add_class("geass-molecular-graph")
    return widget
