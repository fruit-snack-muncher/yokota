"""Tests for oriented planar-code assignment."""

import pytest

from yokota import A, TopologicalGraph, edge, node


def test_planar_code_rotates_outgoing_strands_to_the_top() -> None:
    """Put the two outgoing strands in NE/NW order without reflecting them."""
    graph = TopologicalGraph.from_node_spec([
        ([1, 0, 0, 1], True),
    ])

    assert graph.assign_planar_code([(0, 2)]) == {
        0: {"strands": [0, 1, 1, 0], "sign": True},
    }


def test_reversing_orientation_rotates_planar_code_half_a_turn() -> None:
    """Reverse a component by replacing its seed and rotate its local code 180 degrees."""
    graph = TopologicalGraph.from_node_spec([
        ([1, 0, 0, 1], True),
    ])

    assert graph.assign_planar_code([(0, 0)]) == {
        0: {"strands": [1, 0, 0, 1], "sign": True},
    }
    assert graph.planar_code == {
        0: {"strands": [1, 0, 0, 1], "sign": True},
    }


def test_planar_code_assigns_every_crossing_once() -> None:
    """Build one normalized four-strand entry for every crossing in a link."""
    graph = TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], False),
        ([3, 2, 1, 0], False),
    ])

    planar_code = graph.assign_planar_code([(0, 0), (0, 1)])

    assert planar_code == {
        0: {"strands": [0, 1, 2, 3], "sign": False},
        1: {"strands": [3, 2, 1, 0], "sign": False},
    }


def test_planar_code_rejects_graph_vertices() -> None:
    """Reject vertex diagrams because a vertex has no oriented crossing sign."""
    first, second = edge(0), edge(1)
    graph = TopologicalGraph([
        node("v", [first, second, second, first], "vertex"),
    ])

    with pytest.raises(ValueError, match="no graph vertices"):
        graph.assign_planar_code([])


def test_planar_code_rejects_duplicate_crossing_labels() -> None:
    """Reject duplicate dictionary keys instead of losing one crossing silently."""
    segments = [edge(index) for index in range(4)]
    graph = TopologicalGraph([
        node("x", segments, "crossing", True),
        node("x", list(reversed(segments)), "crossing", False),
    ])

    with pytest.raises(ValueError, match="labels must be unique"):
        graph.assign_planar_code([(0, 0), (0, 1)])


def test_planar_code_records_opposite_explicit_crossing_signs() -> None:
    """Distinguish positive and negative crossings with identical strand order."""
    positive = TopologicalGraph.from_node_spec([([1, 0, 0, 1], True)])
    negative = TopologicalGraph.from_node_spec([([1, 0, 0, 1], False)])

    positive_code = positive.assign_planar_code([(0, 2)])
    negative_code = negative.assign_planar_code([(0, 2)])

    assert positive_code[0]["strands"] == negative_code[0]["strands"]
    assert positive_code[0]["sign"] is True
    assert negative_code[0]["sign"] is False


def test_crossing_swap_returns_new_graph_and_flips_requested_crossing() -> None:
    """Swap one crossing on a new graph while retaining its normalized strands."""
    graph = TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], False),
        ([3, 2, 1, 0], False),
    ])
    original = graph.assign_planar_code([(0, 0), (0, 1)])
    original_strands = original[0]["strands"].copy()
    untouched_entry = {
        "strands": original[1]["strands"].copy(),
        "sign": original[1]["sign"],
    }

    result = graph.crossing_swap(0)

    assert result is not graph
    assert graph.planar_code[0]["sign"] is False
    assert result.planar_code[0] == {
        "strands": original_strands,
        "sign": True,
    }
    assert result.planar_code[1] == untouched_entry
    assert graph.node_list[0].crossing is False
    assert result.node_list[0].crossing is True


def test_crossing_swap_requires_an_assigned_planar_code() -> None:
    """Require an explicit link orientation instead of choosing one implicitly."""
    graph = TopologicalGraph.from_node_spec([([1, 0, 0, 1], True)])

    with pytest.raises(ValueError, match="explicit orientation"):
        graph.crossing_swap(0)


def test_crossing_swap_rejects_unknown_crossing() -> None:
    """Reject a label that does not identify a crossing in the planar code."""
    graph = TopologicalGraph.from_node_spec([([1, 0, 0, 1], True)])
    graph.assign_planar_code([(0, 2)])

    with pytest.raises(ValueError, match="not a crossing"):
        graph.crossing_swap(1)


def test_crossing_swap_changes_the_graph_bracket_polynomial() -> None:
    """Make the returned curl use the opposite over/under crossing data."""
    graph = TopologicalGraph.from_node_spec([([1, 0, 0, 1], True)])
    graph.assign_planar_code([(0, 2)])

    swapped = graph.crossing_swap(0)

    assert graph.bracket_polynomial() == -A**3
    assert swapped.bracket_polynomial() == -A**-3
