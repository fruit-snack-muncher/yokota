"""Regression tests for the Yokota invariant."""

import pytest
from sympy import sympify

from tests.diagram_fixtures import LINK_DICTIONARY
from tests.test_bracket_polynomial import EXPECTED_BRACKETS
from yokota import A, DELTA, TopologicalGraph, edge, node


def evaluated_yokota(graph):
    """Evaluate DELTA and expand the invariant as a Laurent polynomial."""
    return graph.copy().yokota().subs(
        DELTA,
        -A**2 - A**-2,
    ).expand()


def mirror_diagram(graph):
    """Return a copy with every classical crossing switched."""
    mirrored = graph.copy()
    replacements = {
        crossing: node(
            crossing.label,
            crossing.incident_edges,
            "crossing",
            not crossing.crossing,
        )
        for crossing in graph.crossing_list
    }
    mirrored.node_list = tuple(
        replacements.get(diagram_node, diagram_node)
        for diagram_node in graph.node_list
    )
    mirrored.crossing_list = [
        replacements[crossing] for crossing in graph.crossing_list
    ]
    return mirrored


def replace_first_crossing_with_vertex(graph):
    """Turn one crossing into a graph vertex without changing its embedding."""
    target = graph.crossing_list[0]
    replacement = node(
        target.label,
        target.incident_edges,
        "vertex",
    )
    vertexized = graph.copy()
    vertexized.node_list = tuple(
        replacement if diagram_node is target else diagram_node
        for diagram_node in graph.node_list
    )
    vertexized.vertex_list = [
        diagram_node
        for diagram_node in vertexized.node_list
        if diagram_node.node_type == "vertex"
    ]
    vertexized.vertex_number = len(vertexized.vertex_list)
    vertexized.crossing_list = [
        crossing for crossing in graph.crossing_list if crossing is not target
    ]
    vertexized.crossing_number = len(vertexized.crossing_list)
    return vertexized


@pytest.mark.parametrize("name", EXPECTED_BRACKETS)
def test_yokota_on_link_diagrams(name) -> None:
    bracket = sympify(EXPECTED_BRACKETS[name])
    expected = (bracket * bracket.subs(A, A**-1)).expand()

    assert (evaluated_yokota(LINK_DICTIONARY[name]) - expected).expand() == 0


@pytest.mark.parametrize("name", EXPECTED_BRACKETS)
def test_yokota_agrees_for_explicit_mirror_diagrams(name) -> None:
    graph = LINK_DICTIONARY[name]
    mirror = mirror_diagram(graph)

    transformed = evaluated_yokota(graph).subs(A, A**-1).expand()
    mirror_value = evaluated_yokota(mirror)

    assert (transformed - mirror_value).expand() == 0


@pytest.mark.parametrize(
    "name",
    [
        name
        for name, graph in LINK_DICTIONARY.items()
        if graph.crossing_number > 0
    ],
)
def test_yokota_of_vertexized_link_diagram_agrees_with_mirror(name) -> None:
    graph = replace_first_crossing_with_vertex(LINK_DICTIONARY[name])
    mirror = mirror_diagram(graph)

    transformed = evaluated_yokota(graph).subs(A, A**-1).expand()
    mirror_value = evaluated_yokota(mirror)

    assert (transformed - mirror_value).expand() == 0


def test_yokota_one_vertex_example() -> None:
    first, second = edge("first"), edge("second")
    graph = TopologicalGraph([
        node("vertex", [first, first, second, second], "vertex"),
    ])

    assert (graph.yokota() - (DELTA**3 - DELTA)).expand() == 0


def test_yokota_uses_every_two_vertex_resolution() -> None:
    segments = [edge(index) for index in range(4)]
    graph = TopologicalGraph([
        node(0, [segments[3], segments[1], segments[0], segments[2]], "vertex"),
        node(1, [segments[2], segments[0], segments[1], segments[3]], "vertex"),
    ])

    brackets = [
        graph.vertex_resolution(bits).bracket_polynomial()
        for bits in ("00", "01", "10", "11")
    ]

    assert brackets == [DELTA, 1, 1, DELTA]
    assert (graph.yokota() - (2*DELTA**4 - 4*DELTA**2 + 2)).expand() == 0


def test_yokota_computation_does_not_mutate_graph() -> None:
    graph = LINK_DICTIONARY["positive_t_3_4"]
    original_parents = graph.edge_parent.copy()
    original_sizes = graph.edge_sizes.copy()
    original_crossings = graph.crossing_list.copy()

    graph.yokota()

    assert graph.edge_parent == original_parents
    assert graph.edge_sizes == original_sizes
    assert graph.crossing_list == original_crossings
    assert graph.crossing_number == len(original_crossings)
