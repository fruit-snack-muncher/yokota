"""Regression tests for Kauffman bracket computations."""

from sympy import sympify

from tests.diagram_fixtures import EXPECTED_BRACKETS, LINK_DICTIONARY
from yokota import A, DELTA, TopologicalGraph


def evaluated_bracket(graph):
    """Evaluate DELTA and expand the bracket as a Laurent polynomial in A."""
    return graph.copy().bracket_polynomial().subs(
        DELTA,
        -A**2 - A**-2,
    ).expand()


def evaluated_expected(key):
    """Normalize an expected bracket to the same Laurent-polynomial form."""
    return sympify(EXPECTED_BRACKETS[key]).subs(
        DELTA,
        -A**2 - A**-2,
    ).expand()


def test_unknot_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the resolved unknot fixture. It must equal one."""
    assert evaluated_bracket(LINK_DICTIONARY["unknot"]) == evaluated_expected("unknot")


def test_two_component_unlink_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of two disjoint trivial components. It must equal the loop value."""
    assert evaluated_bracket(
        LINK_DICTIONARY["two_component_unlink"]
    ) == evaluated_expected("two_component_unlink")


def test_crossing_free_bracket_polynomial_is_fully_expanded() -> None:
    """Compute a three-component unlink from a vertex resolution.

    Its bracket must be an expanded Laurent sum, not a power of the loop value.
    """
    graph = TopologicalGraph.from_node_spec(
        [
            ([0, 1, 1, 0], None),
            ([2, 2, 3, 3], None),
        ]
    ).vertex_resolution("00")

    bracket = graph.bracket_polynomial()

    assert bracket == A**4 + 2 + A**-4
    assert bracket.is_Add


def test_rolfsen_3_1_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Rolfsen trefoil diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["3_1"]) == evaluated_expected("3_1")


def test_rolfsen_4_1_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Rolfsen figure-eight diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["4_1"]) == evaluated_expected("4_1")


def test_rolfsen_5_1_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Rolfsen cinquefoil diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["5_1"]) == evaluated_expected("5_1")


def test_thistlethwaite_l2a1_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Thistlethwaite Hopf-link diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["L2a1"]) == evaluated_expected("L2a1")


def test_thistlethwaite_l4a1_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Thistlethwaite Solomon-link diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["L4a1"]) == evaluated_expected("L4a1")


def test_thistlethwaite_l6a4_bracket_polynomial_matches_expected() -> None:
    """Compute the bracket of the Borromean-rings diagram. It must match the tabulated Laurent polynomial."""
    assert evaluated_bracket(LINK_DICTIONARY["L6a4"]) == evaluated_expected("L6a4")


def test_positive_curl_bracket_polynomial_matches_expected() -> None:
    """Evaluate an unknot diagram with a positive curl. Its bracket must acquire the expected positive R1 factor."""
    assert evaluated_bracket(LINK_DICTIONARY["+_curl"]) == evaluated_expected("+_curl")


def test_negative_curl_bracket_polynomial_matches_expected() -> None:
    """Evaluate an unknot diagram with a negative curl. Its bracket must acquire the expected negative R1 factor."""
    assert evaluated_bracket(LINK_DICTIONARY["-_curl"]) == evaluated_expected("-_curl")


def test_r2_unlink_bracket_polynomial_matches_expected() -> None:
    """Evaluate an unlink diagram containing a cancelling crossing pair. Its bracket must be unchanged by the R2 move."""
    assert evaluated_bracket(LINK_DICTIONARY["r2_unlink"]) == evaluated_expected(
        "r2_unlink"
    )


def test_positive_r3_top_ou_bracket_polynomial_matches_expected() -> None:
    """Evaluate the positive R3 diagram with its top strand over-under. Its bracket must match the fixture expectation."""
    assert evaluated_bracket(LINK_DICTIONARY["+_r3_top_ou"]) == evaluated_expected(
        "+_r3_top_ou"
    )


def test_positive_r3_bottom_uo_bracket_polynomial_matches_expected() -> None:
    """Evaluate the positive R3 counterpart with its bottom strand under-over. Its bracket must match the same R3 value."""
    assert evaluated_bracket(LINK_DICTIONARY["+_r3_bottom_uo"]) == evaluated_expected(
        "+_r3_bottom_uo"
    )


def test_negative_r3_top_ou_bracket_polynomial_matches_expected() -> None:
    """Evaluate the negative R3 diagram with its top strand over-under. Its bracket must match the fixture expectation."""
    assert evaluated_bracket(LINK_DICTIONARY["-_r3_top_ou"]) == evaluated_expected(
        "-_r3_top_ou"
    )


def test_negative_r3_bottom_uo_bracket_polynomial_matches_expected() -> None:
    """Evaluate the negative R3 counterpart with its bottom strand under-over. Its bracket must match the same R3 value."""
    assert evaluated_bracket(LINK_DICTIONARY["-_r3_bottom_uo"]) == evaluated_expected(
        "-_r3_bottom_uo"
    )
