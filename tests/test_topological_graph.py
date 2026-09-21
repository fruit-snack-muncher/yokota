import pytest

from yokota import A, DELTA, TopologicalGraph, edge, node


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


def test_bracket_polynomial_of_hopf_link() -> None:
    e0, e1, e2, e3 = (edge(i) for i in range(4))
    hopf_node_list = [
        node(0, [e3, e2, e0, e1], "crossing", False),
        node(1, [e1, e0, e2, e3], "crossing", False),
    ]

    bracket = TopologicalGraph(hopf_node_list).bracket_polynomial()
    expected = (A**2 + A**-2) * DELTA + 2

    assert (bracket - expected).expand() == 0
    assert bracket.subs(DELTA, -A**2 - A**-2).expand() == -A**4 - A**-4


def test_bracket_polynomial_of_right_handed_trefoil() -> None:
    e0, e1, e2, e3, e4, e5 = (edge(i) for i in range(6))
    trefoil_node_list = [
        node(0, [e5, e4, e0, e1], "crossing", False),
        node(1, [e1, e0, e2, e3], "crossing", False),
        node(2, [e3, e2, e4, e5], "crossing", False),
    ]

    bracket = TopologicalGraph(trefoil_node_list).bracket_polynomial()
    expected = A**3 * DELTA**2 + 3 * A * DELTA + 3 * A**-1 + A**-3 * DELTA

    assert (bracket - expected).expand() == 0
    assert bracket.subs(DELTA, -A**2 - A**-2).expand() == A**7 - A**3 - A**-5
