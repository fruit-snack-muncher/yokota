"""HOMFLYPT checks against named knots in the Rolfsen table."""

import pytest

from tests.diagram_fixtures import EXPECTED_HOMFLYPT, LINK_DICTIONARY, ORIENTATIONS


@pytest.mark.parametrize("name", ("unknot", "3_1", "4_1", "5_1"))
def test_named_knot_homflypt_matches_rolfsen_table(name: str) -> None:
    graph = LINK_DICTIONARY[name].copy()
    if graph.crossing_number:
        graph.assign_planar_code(ORIENTATIONS[name])

    assert graph.homflypt() == EXPECTED_HOMFLYPT[name]


def test_homflypt_requires_an_explicit_orientation() -> None:
    graph = LINK_DICTIONARY["3_1"].copy()

    with pytest.raises(ValueError, match="explicit orientation"):
        graph.homflypt()
