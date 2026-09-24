import pytest

from yokota import A, TopologicalGraph, edge, node


def four_edges() -> tuple[edge, edge, edge, edge]:
    return tuple(edge(label) for label in range(4))


@pytest.mark.parametrize(
    ("node_type", "crossing"),
    [("vertex", True), ("crossing", None)],
)
def test_node_rejects_inconsistent_crossing_type(node_type, crossing) -> None:
    """Construct nodes with incompatible type and crossing values. Each invalid combination must be rejected."""
    with pytest.raises(ValueError):
        node("n", four_edges(), node_type, crossing)


def test_node_requires_exactly_four_incident_edges() -> None:
    """Construct a node with only three incident segments. A four-regular node must reject that degree."""
    with pytest.raises(ValueError, match="4 incident_edges"):
        node("n", list(four_edges())[:3], "vertex")


@pytest.mark.parametrize("bitstring", ["", "00", "x"])
def test_vertex_resolution_rejects_invalid_bitstrings(bitstring) -> None:
    """Pass malformed or incorrectly sized resolution strings. The graph must reject every invalid encoding."""
    graph = TopologicalGraph([node("v", four_edges(), "vertex")])

    with pytest.raises(ValueError):
        graph.vertex_resolution(bitstring)


def test_vertex_resolution_is_nonmutating_and_counts_components() -> None:
    """Resolve one vertex horizontally and inspect the resulting components. The source graph must remain unresolved."""
    edges = four_edges()
    vertex = node("v", edges, "vertex")
    graph = TopologicalGraph([vertex])

    resolved = graph.vertex_resolution("0")

    assert graph.vertex_number == 1
    assert resolved.vertex_number == 0
    assert resolved.edge_find(edges[0]) == resolved.edge_find(edges[1])
    assert resolved.edge_find(edges[2]) == resolved.edge_find(edges[3])
    assert resolved.edge_find(edges[0]) != resolved.edge_find(edges[2])
    assert resolved.bracket_polynomial() == -A**2 - A**-2


@pytest.mark.parametrize(
    ("bit", "joined_quadrants", "separate_quadrants"),
    [
        ("0", ((0, 1), (2, 3)), ((0, 2), (0, 3), (1, 2), (1, 3))),
        ("1", ((0, 3), (1, 2)), ((0, 1), (0, 2), (1, 3), (2, 3))),
    ],
)
def test_vertex_resolution_uses_documented_quadrant_pairing(
    bit, joined_quadrants, separate_quadrants
) -> None:
    """Resolve an isolated vertex with each supported bit. Zero must pair horizontally, while one pairs vertically."""
    edges = four_edges()
    graph = TopologicalGraph([node("v", edges, "vertex")])

    resolved = graph.vertex_resolution(bit)

    for first, second in joined_quadrants:
        assert resolved.edge_find(edges[first]) == resolved.edge_find(edges[second])
    for first, second in separate_quadrants:
        assert resolved.edge_find(edges[first]) != resolved.edge_find(edges[second])


def test_vertex_resolution_matches_bits_to_vertices_in_node_list_order() -> None:
    """Resolve two vertices separated by a crossing in node order. The bits must skip the crossing and preserve it."""
    shared_edges = four_edges()
    crossing_edges = (edge("crossing-0"), edge("crossing-1"))
    crossing = node(
        "c",
        (crossing_edges[0], crossing_edges[1]) * 2,
        "crossing",
        True,
    )
    graph = TopologicalGraph([
        node("first", shared_edges, "vertex"),
        crossing,
        node(
            "second",
            (shared_edges[0], shared_edges[2], shared_edges[3], shared_edges[1]),
            "vertex",
        ),
    ])

    resolved = graph.vertex_resolution("01")

    assert resolved.edge_find(shared_edges[0]) == resolved.edge_find(shared_edges[1])
    assert resolved.edge_find(shared_edges[2]) == resolved.edge_find(shared_edges[3])
    assert resolved.edge_find(shared_edges[0]) != resolved.edge_find(shared_edges[3])
    assert resolved.vertex_list == []
    assert resolved.vertex_number == 0
    assert resolved.crossing_list == [crossing]
    assert resolved.crossing_number == 1


def test_vertex_resolution_does_not_modify_source_union_find_state() -> None:
    """Resolve a vertex and compare both union-find stores with snapshots. The result must own independent state."""
    edges = four_edges()
    graph = TopologicalGraph([node("v", edges, "vertex")])
    original_parents = graph.edge_parent.copy()
    original_sizes = graph.edge_sizes.copy()
    original_vertices = graph.vertex_list.copy()

    resolved = graph.vertex_resolution("1")

    assert resolved is not graph
    assert graph.edge_parent == original_parents
    assert graph.edge_sizes == original_sizes
    assert graph.vertex_list == original_vertices
    assert graph.vertex_number == 1
    assert resolved.edge_parent is not graph.edge_parent
    assert resolved.edge_sizes is not graph.edge_sizes


def test_vertex_resolution_preserves_existing_edge_unions_in_copy() -> None:
    """Pre-union two segments before resolving a vertex. The copied state must retain that union without leaking new ones back."""
    edges = four_edges()
    graph = TopologicalGraph([node("v", edges, "vertex")])
    graph.edge_union(edges[0], edges[2])

    resolved = graph.vertex_resolution("0")

    assert resolved.component_count() == 1
    assert graph.component_count() == 3


def test_crossing_resolution_returns_two_independent_branches() -> None:
    """Resolve one crossing into its two skein branches. Both branches must remove the crossing and use their proper pairings."""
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
    """Resolve a vertex before resolving a crossing on the same segments. The crossing branches must retain earlier unions."""
    edges = four_edges()
    graph = TopologicalGraph([
        node("v", edges, "vertex"),
        node("c", edges, "crossing", False),
    ])

    vertex_resolved = graph.vertex_resolution("0")
    _, infinity_resolution = vertex_resolved.crossing_resolution(0)

    assert infinity_resolution.component_count() == 1


def test_from_node_spec_builds_vertices_and_crossings() -> None:
    """Build a mixed diagram from indexed node specifications. Node types, crossing signs, and shared segment identities must agree."""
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
