import pytest

from yokota import DELTA, TopologicalGraph, edge, node


def four_edges() -> tuple[edge, edge, edge, edge]:
    return tuple(edge(label) for label in range(4))


@pytest.mark.parametrize(
    ("node_type", "crossing"),
    [("vertex", True), ("crossing", None)],
)
def test_node_rejects_inconsistent_crossing_type(node_type, crossing) -> None:
    with pytest.raises(ValueError):
        node("n", four_edges(), node_type, crossing)


def test_node_requires_exactly_four_incident_edges() -> None:
    with pytest.raises(ValueError, match="4 incident_edges"):
        node("n", list(four_edges())[:3], "vertex")


@pytest.mark.parametrize("bitstring", ["", "00", "x"])
def test_vertex_resolution_rejects_invalid_bitstrings(bitstring) -> None:
    graph = TopologicalGraph([node("v", four_edges(), "vertex")])

    with pytest.raises(ValueError):
        graph.vertex_resolution(bitstring)


def test_vertex_resolution_is_nonmutating_and_counts_components() -> None:
    edges = four_edges()
    vertex = node("v", edges, "vertex")
    graph = TopologicalGraph([vertex])

    resolved = graph.vertex_resolution("0")

    assert graph.vertex_number == 1
    assert resolved.vertex_number == 0
    assert resolved.edge_find(edges[0]) == resolved.edge_find(edges[1])
    assert resolved.edge_find(edges[2]) == resolved.edge_find(edges[3])
    assert resolved.edge_find(edges[0]) != resolved.edge_find(edges[2])
    assert resolved.bracket_polynomial() == DELTA


def test_crossing_resolution_returns_two_independent_branches() -> None:
    edges = four_edges()
    crossing = node("c", edges, "crossing", False)
    graph = TopologicalGraph([crossing])

    zero_resolution, infinity_resolution = graph.crossing_resolution(0)

    assert graph.crossing_number == 1
    assert zero_resolution.crossing_number == 0
    assert infinity_resolution.crossing_number == 0
    assert zero_resolution.edge_find(edges[0]) == zero_resolution.edge_find(edges[1])
    assert infinity_resolution.edge_find(edges[0]) == infinity_resolution.edge_find(edges[3])


def test_crossing_resolution_preserves_prior_vertex_unions() -> None:
    edges = four_edges()
    graph = TopologicalGraph([
        node("v", edges, "vertex"),
        node("c", edges, "crossing", False),
    ])

    vertex_resolved = graph.vertex_resolution("0")
    _, infinity_resolution = vertex_resolved.crossing_resolution(0)

    assert infinity_resolution.component_count() == 1


def test_from_node_spec_builds_vertices_and_crossings() -> None:
    graph = TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], None),
        ([0, 1, 2, 3], True),
    ])

    assert graph.vertex_number == 1
    assert graph.crossing_number == 1
    assert graph.node_list[0].node_type == "vertex"
    assert graph.node_list[0].crossing is None
    assert graph.node_list[1].node_type == "crossing"
    assert graph.node_list[1].crossing is True
    assert graph.node_list[0].incident_edges == graph.node_list[1].incident_edges
