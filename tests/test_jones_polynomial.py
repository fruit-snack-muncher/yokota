"""Tests for oriented writhe and Jones-polynomial computations."""

import pytest
from sympy import Rational

from tests.diagram_fixtures import EXPECTED_JONES, LINK_DICTIONARY
from yokota import T, TopologicalGraph


ORIENTATIONS = {
    "unknot": [],
    "two_component_unlink": [],
    "3_1": [(0, 2)],
    "4_1": [(0, 2)],
    "5_1": [(0, 2)],
    "L2a1": [(0, 2), (0, 3)],
    "L4a1": [(0, 1), (3, 1)],
    "L6a4": [(0, 1), (1, 2), (4, 3)],
    "+_curl": [(0, 2)],
    "-_curl": [(0, 2)],
    "r2_unlink": [(0, 2), (0, 3)],
    "+_r3_top_ou": [(0, 1), (1, 2)],
    "+_r3_bottom_uo": [(0, 1), (1, 1)],
    "-_r3_top_ou": [(0, 1), (1, 1)],
    "-_r3_bottom_uo": [(0, 1), (1, 2)],
}


def expected_jones(name):
    """Compute a fixture's Jones polynomial using its explicit orientation."""
    return LINK_DICTIONARY[name].jones_polynomial(ORIENTATIONS[name])


def test_unknot_jones_polynomial_matches_expected() -> None:
    """The crossing-free unknot must equal its tabulated Jones value."""
    assert expected_jones("unknot") == EXPECTED_JONES["unknot"]


def test_two_component_unlink_jones_polynomial_matches_expected() -> None:
    """The crossing-free two-component unlink must equal its tabulated value."""
    assert expected_jones("two_component_unlink") == EXPECTED_JONES["two_component_unlink"]


def test_3_1_jones_polynomial_matches_expected() -> None:
    """The trefoil's normalized bracket must equal its tabulated Jones value."""
    assert expected_jones("3_1") == EXPECTED_JONES["3_1"]


def test_4_1_jones_polynomial_matches_expected() -> None:
    """The figure-eight knot's normalized bracket must equal its tabulated value."""
    assert expected_jones("4_1") == EXPECTED_JONES["4_1"]


def test_5_1_jones_polynomial_matches_expected() -> None:
    """The cinquefoil's normalized bracket must equal its tabulated value."""
    assert expected_jones("5_1") == EXPECTED_JONES["5_1"]


def test_l2a1_jones_polynomial_matches_expected() -> None:
    """The Hopf link's oriented Jones polynomial must equal its tabulated value."""
    assert expected_jones("L2a1") == EXPECTED_JONES["L2a1"]


def test_l4a1_jones_polynomial_matches_expected() -> None:
    """The Solomon link's normalized bracket must equal its tabulated value."""
    assert expected_jones("L4a1") == EXPECTED_JONES["L4a1"]


def test_l6a4_jones_polynomial_matches_expected() -> None:
    """The Borromean-rings diagram must equal its tabulated Jones value."""
    assert expected_jones("L6a4") == EXPECTED_JONES["L6a4"]


def test_positive_curl_jones_polynomial_matches_expected() -> None:
    """The normalized positive R1 curl must equal the tabulated value one."""
    assert expected_jones("+_curl") == EXPECTED_JONES["+_curl"]


def test_negative_curl_jones_polynomial_matches_expected() -> None:
    """The normalized negative R1 curl must equal the tabulated value one."""
    assert expected_jones("-_curl") == EXPECTED_JONES["-_curl"]


def test_r2_unlink_jones_polynomial_matches_expected() -> None:
    """The R2 pair must normalize to the tabulated unlink value."""
    assert expected_jones("r2_unlink") == EXPECTED_JONES["r2_unlink"]


def test_positive_r3_top_ou_jones_polynomial_matches_expected() -> None:
    """The positive top-OU R3 diagram must match its verified expectation."""
    assert expected_jones("+_r3_top_ou") == EXPECTED_JONES["+_r3_top_ou"]


def test_positive_r3_bottom_uo_jones_polynomial_matches_expected() -> None:
    """The positive bottom-UO R3 diagram must match its verified expectation."""
    assert expected_jones("+_r3_bottom_uo") == EXPECTED_JONES["+_r3_bottom_uo"]


def test_negative_r3_top_ou_jones_polynomial_matches_expected() -> None:
    """The negative top-OU R3 diagram must match its verified expectation."""
    assert expected_jones("-_r3_top_ou") == EXPECTED_JONES["-_r3_top_ou"]


def test_negative_r3_bottom_uo_jones_polynomial_matches_expected() -> None:
    """The negative bottom-UO R3 diagram must match its verified expectation."""
    assert expected_jones("-_r3_bottom_uo") == EXPECTED_JONES["-_r3_bottom_uo"]


def test_positive_r3_pair_has_the_same_jones_polynomial() -> None:
    """The two positive R3 realizations must produce identical Jones values."""
    assert expected_jones("+_r3_top_ou") == expected_jones("+_r3_bottom_uo")


def test_negative_r3_pair_has_the_same_jones_polynomial() -> None:
    """The two negative R3 realizations must produce identical Jones values."""
    assert expected_jones("-_r3_top_ou") == expected_jones("-_r3_bottom_uo")


def test_positive_curl_has_positive_writhe_and_trivial_jones_polynomial() -> None:
    """Orient the positive curl explicitly; its R1 correction must give one."""
    graph = LINK_DICTIONARY["+_curl"]
    orientation = [(0, 2)]

    assert graph.writhe(orientation) == 1
    assert graph.jones_polynomial(orientation) == 1


def test_negative_curl_has_negative_writhe_and_trivial_jones_polynomial() -> None:
    """Orient the negative curl explicitly; its inverse correction must give one."""
    graph = LINK_DICTIONARY["-_curl"]
    orientation = [(0, 2)]

    assert graph.writhe(orientation) == -1
    assert graph.jones_polynomial(orientation) == 1


def test_reversing_a_knot_orientation_does_not_change_writhe() -> None:
    """Reverse the trefoil's sole component; every local crossing sign remains fixed."""
    graph = LINK_DICTIONARY["3_1"]

    assert graph.writhe([(0, 2)]) == -3
    assert graph.writhe([(0, 0)]) == -3


def test_trefoil_jones_polynomial_uses_exact_symbolic_exponents() -> None:
    """Normalize the fixture trefoil and retain exact, non-floating exponents."""
    graph = LINK_DICTIONARY["3_1"]

    assert graph.jones_polynomial([(0, 2)]) == (
        T**-1 + T**-3 - T**-4
    )


def test_reorienting_one_hopf_component_changes_oriented_writhe() -> None:
    """Reverse one Hopf-link component; both mixed crossing signs must reverse."""
    graph = LINK_DICTIONARY["L2a1"]

    assert graph.writhe([(0, 2), (0, 3)]) == -2
    assert graph.writhe([(0, 0), (0, 3)]) == 2
    assert graph.jones_polynomial([(0, 2), (0, 3)]) == (
        -T**Rational(-1, 2) - T**Rational(-5, 2)
    )


def test_writhe_requires_one_orientation_seed_per_component() -> None:
    """Reject missing and duplicate seeds instead of inventing link orientations."""
    graph = LINK_DICTIONARY["L2a1"]

    with pytest.raises(ValueError, match="every link component"):
        graph.writhe([(0, 2)])
    with pytest.raises(ValueError, match="already oriented component"):
        graph.writhe([(0, 2), (1, 1)])


def test_writhe_rejects_graph_vertices() -> None:
    """A four-valent graph vertex has no straight-through oriented link strand."""
    graph = TopologicalGraph.from_node_spec([
        ([0, 1, 1, 0], None),
    ])

    with pytest.raises(ValueError, match="no graph vertices"):
        graph.writhe([(0, 0)])
