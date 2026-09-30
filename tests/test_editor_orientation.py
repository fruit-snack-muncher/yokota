"""Component-wide orientation behavior in the visual editor."""

from types import SimpleNamespace

from tests.diagram_fixtures import LINK_DICTIONARY
from yokota.editor import EditorEdge, EditorNode, QUADRANTS, TopologicalGraphEditor


def test_hopf_orientation_reversal_replaces_seed_and_preserves_other_component():
    """Reversing an edge reverses its whole component and updates Jones input."""
    graph = LINK_DICTIONARY["L2a1"]
    editor = object.__new__(TopologicalGraphEditor)
    editor.nodes, editor.edges = {}, {}
    endpoints = {}
    for i, node in enumerate(graph.node_list):
        ports = dict(zip(QUADRANTS, (e.label for e in node.incident_edges)))
        editor.nodes[i] = EditorNode(i, 0, 0, node.crossing, ports)
        for quadrant, edge_id in ports.items():
            endpoints.setdefault(edge_id, []).append((i, quadrant))
    editor.edges = {i: EditorEdge(i, *ends) for i, ends in endpoints.items()}
    editor.status = SimpleNamespace(set=lambda value: None)
    editor.orientation_seeds = []
    editor._orient_component(0)
    first_component = editor.edge_directions.copy()
    assert len(first_component) == 2
    editor._orient_component(next(i for i in editor.edges if i not in first_component))
    before = editor.edge_directions.copy()
    old_writhe = graph.writhe(editor._current_orientation())
    editor._orient_component(0)
    assert len(editor.orientation_seeds) == 2
    assert len(editor.edge_directions) == 4
    for i, outgoing in before.items():
        assert (editor.edge_directions[i] != outgoing) == (i in first_component)
    assert graph.writhe(editor._current_orientation()) == -old_writhe
    assert set(editor.edges) == set(editor.edge_directions)


def test_open_strand_forces_orientation_through_crossing():
    """A seed forces both directions across a crossing even before closure."""
    editor = object.__new__(TopologicalGraphEditor)
    editor.nodes = {i: EditorNode(i, 0, 0, True) for i in range(3)}
    editor.edges = {
        0: EditorEdge(0, (0, "NE"), (1, "SW")),
        1: EditorEdge(1, (1, "NE"), (2, "SW")),
    }
    for i, edge in editor.edges.items():
        for n, q in (edge.first, edge.second):
            editor.nodes[n].ports[q] = i
    editor.orientation_seeds = [(1, "NE")]
    editor._sync_orientations()
    assert editor.edge_directions == {0: (0, "NE"), 1: (1, "NE")}
    editor.edges.pop(1)
    editor.nodes[1].ports["NE"] = editor.nodes[2].ports["SW"] = None
    editor._sync_orientations()
    assert editor.orientation_seeds == []
    assert editor.edge_directions == {}
