"""Regression tests for Kauffman bracket computations."""

import pytest

from tests.diagram_fixtures import LINK_DICTIONARY
from yokota import A, DELTA, TopologicalGraph


def evaluated_bracket(graph):
    """Evaluate DELTA and expand the bracket as a Laurent polynomial in A."""
    return graph.copy().bracket_polynomial().subs(
        DELTA,
        -A**2 - A**-2,
    ).expand()


EXPECTED_BRACKETS = {
    "unknot": 1,
    "two_component_unlink": -A**2 - A**-2,
    "positive_curl": -A**3,
    "negative_curl": -A**-3,
    "r2_unlink": -A**2 - A**-2,
    "positive_hopf": -A**4 - A**-4,
    "negative_hopf": -A**4 - A**-4,
    "positive_trefoil": A**-7 - A**-3 - A**5,
    "negative_trefoil": A**7 - A**3 - A**-5,
    "figure_eight": A**8 - A**4 + 1 - A**-4 + A**-8,
    "positive_cinquefoil": -A**7 - A**-1 + A**-5 - A**-9 + A**-13,
    "negative_cinquefoil": A**13 - A**9 + A**5 - A - A**-7,
    "positive_solomon": -A**6 - A**-2 + A**-6 - A**-10,
    "borromean_rings": (
        -A**12 + 3*A**8 - 2*A**4 + 4
        - 2*A**-4 + 3*A**-8 - A**-12
    ),
    "positive_t_3_4": A**12 + A**4 - A**-8,
}


@pytest.mark.parametrize("name", EXPECTED_BRACKETS)
def test_link_bracket_polynomial(name) -> None:
    actual = evaluated_bracket(LINK_DICTIONARY[name])
    expected = EXPECTED_BRACKETS[name]

    assert (actual - expected).expand() == 0
    assert not actual.has(DELTA)


@pytest.mark.parametrize(
    ("positive_name", "negative_name"),
    [
        ("positive_curl", "negative_curl"),
        ("positive_hopf", "negative_hopf"),
        ("positive_trefoil", "negative_trefoil"),
        ("positive_cinquefoil", "negative_cinquefoil"),
    ],
)
def test_mirror_replaces_a_with_its_inverse(
    positive_name,
    negative_name,
) -> None:
    positive = evaluated_bracket(LINK_DICTIONARY[positive_name])
    negative = evaluated_bracket(LINK_DICTIONARY[negative_name])

    assert (positive.subs(A, A**-1) - negative).expand() == 0


def test_bracket_computation_does_not_mutate_graph() -> None:
    graph = LINK_DICTIONARY["positive_t_3_4"]
    original_parents = graph.edge_parent.copy()
    original_sizes = graph.edge_sizes.copy()
    original_crossings = graph.crossing_list.copy()

    graph.bracket_polynomial()

    assert graph.edge_parent == original_parents
    assert graph.edge_sizes == original_sizes
    assert graph.crossing_list == original_crossings
    assert graph.crossing_number == len(original_crossings)


def bracket_in_reverse_crossing_order(graph):
    """Compute the bracket while always resolving the last crossing first."""
    if graph.crossing_number == 0:
        return DELTA ** (graph.component_count() - 1)

    first, second = graph.crossing_resolution(graph.crossing_number - 1)
    return (
        A * bracket_in_reverse_crossing_order(first)
        + A**-1 * bracket_in_reverse_crossing_order(second)
    )


def test_crossing_resolution_order_does_not_change_bracket() -> None:
    graph = LINK_DICTIONARY["borromean_rings"]
    ordinary = graph.bracket_polynomial()
    reversed_order = bracket_in_reverse_crossing_order(graph.copy())

    assert (ordinary - reversed_order).expand() == 0


def test_positive_reidemeister_one_multiplies_by_negative_a_cubed() -> None:
    base = evaluated_bracket(LINK_DICTIONARY["unknot"])
    positive = evaluated_bracket(LINK_DICTIONARY["positive_curl"])

    assert (positive - (-A**3 * base)).expand() == 0


def test_negative_reidemeister_one_multiplies_by_negative_a_inverse_cubed() -> None:
    base = evaluated_bracket(LINK_DICTIONARY["unknot"])
    negative = evaluated_bracket(LINK_DICTIONARY["negative_curl"])

    assert (negative - (-A**-3 * base)).expand() == 0


def test_reidemeister_two_preserves_bracket() -> None:
    base = evaluated_bracket(LINK_DICTIONARY["two_component_unlink"])
    moved = evaluated_bracket(LINK_DICTIONARY["r2_unlink"])

    assert (base - moved).expand() == 0


@pytest.mark.parametrize(
    ("left_name", "right_name"),
    [
        ("r3_positive_left", "r3_positive_right"),
        ("r3_negative_left", "r3_negative_right"),
    ],
)
def test_reidemeister_three_preserves_bracket(left_name, right_name) -> None:
    left = evaluated_bracket(LINK_DICTIONARY[left_name])
    right = evaluated_bracket(LINK_DICTIONARY[right_name])

    assert (left - right).expand() == 0


@pytest.mark.parametrize(
    "crossing_spec",
    [
        [],
        [([0, 1, 2], True)],
        [([0, 0, 2, 2], True)],
        [([0, 0, 1, 1], "positive")],
    ],
)
def test_from_crossing_spec_rejects_malformed_diagrams(crossing_spec) -> None:
    with pytest.raises((TypeError, ValueError)):
        TopologicalGraph.from_crossing_spec(crossing_spec)
