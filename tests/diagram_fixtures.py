"""Link diagrams used by the invariant regression tests."""

from sympy import Rational as r
from yokota import TopologicalGraph, edge, node, A, T, Z


def _resolved_vertex_graph(incident_indices):
    segments = [edge(0), edge(1)]
    vertex = node(
        "v",
        [segments[index] for index in incident_indices],
        "vertex",
    )
    return TopologicalGraph([vertex]).vertex_resolution("0")


"""
Due to the geometric constraints of the way I've defined + and -
crossings, reconstructing the diagrams will definitely take some
squinting. Remember incident edges are always listed (NE, NW, SW, SE).

Taken from the Thistlethwaite Link Table and the Rolfsen knot table.
 -> (https://katlas.org/wiki/The_Thistlethwaite_Link_Table).
 -> (https://katlas.org/wiki/The_Rolfsen_Knot_Table).

The names of each knot/link are with reference to those in each of the
tables, and diagrams are directly borrowed after.
"""

LINK_DICTIONARY = {
    "unknot": _resolved_vertex_graph([0, 1, 1, 0]),
    "two_component_unlink": _resolved_vertex_graph([0, 0, 1, 1]),

    # trefoil; Rolfsen
    "3_1": TopologicalGraph.from_node_spec([
        ([3, 0, 1, 2], False),
        ([4, 2, 1, 5], True),
        ([0, 3, 4, 5], False),
    ]),

    # i.e. Figure 8 knot; Rolfsen
    "4_1": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], True),
        ([1, 4, 5, 2], True),
        ([6, 3, 5, 7], False),
        ([7, 4, 0, 6], False),
    ]),

    # i.e. Cinquefoil knot; Rolfsen
    "5_1": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], True),
        ([4, 5, 2, 1], False),
        ([8, 5, 4, 9], True),
        ([6, 8, 9, 7], True),
        ([6, 7, 0, 3], False),
    ]),

    # i.e. Hopf link; Thistlethwaite 
    "L2a1": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], False),
        ([3, 2, 1, 0], False),
    ]),

    # i.e. Solomon knot; Thistlethwaite 
    "L4a1": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], True),
        ([3, 2, 7, 6], True),
        ([5, 4, 6, 7], True),
        ([1, 0, 4, 5], True),
    ]),

    # i.e. Borromean rings; Thistlethwaite 
    "L6a4": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 3], False),
        ([6, 4, 0, 8], True),
        ([4, 5, 7, 1], True),
        ([10, 9, 5, 6], True),
        ([10, 8, 3, 11], False),
        ([7, 9, 11, 2], False),
    ]),

    # Test r1 on the unknot with positive/negative crossings.
    "+_curl": TopologicalGraph.from_node_spec([
        ([1, 0, 0, 1], True),
    ]),
    "-_curl": TopologicalGraph.from_node_spec([
        ([1, 0, 0, 1], False),
    ]),

    # Tests r2 with a simple unlink.
    "r2_unlink": TopologicalGraph.from_node_spec([
        ([3, 1, 0, 2], True),
        ([2, 0, 1, 3], False),
    ]),

    # Tests r3 with various orientations.
    "+_r3_top_ou": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 2], True),
        ([3, 4, 5, 1], True),
        ([4, 3, 0, 5], True),
    ]),
    "+_r3_bottom_uo": TopologicalGraph.from_node_spec([
        ([0, 0, 1, 2], True),
        ([1, 5, 4, 3], True),
        ([5, 2, 3, 4], True),
    ]),
    "-_r3_top_ou": TopologicalGraph.from_node_spec([
        ([0, 1, 2, 2], False),
        ([3, 5, 1, 4], False),
        ([5, 3, 4, 0], False),
    ]),
    "-_r3_bottom_uo": TopologicalGraph.from_node_spec([
        ([0, 0, 1, 2], False),
        ([3, 1, 5, 4], False),
        ([2, 3, 4, 5], False),
    ]),

    # For the Yokota invariant: twisting two edges at a vertex.
    "r5": TopologicalGraph.from_node_spec([
        ([1, 0, 0, 2], None),
        ([3, 1, 2, 3], True),
    ])
}


EXPECTED_BRACKETS = {
    "unknot": 1,
    "two_component_unlink": -A**2 - A**-2,

    "3_1": A**7 - A**3 - A**-5,
    "4_1": A**8 - A**4 + 1 - A**-4 + A**-8,
    "5_1": A**13 - A**9 + A**5 - A - A**-7,
    "L2a1": - A**4 - A**-4,
    "L4a1": -A**6 - A**-2 + A**-6 - A**-10,
    "L6a4": -A**12 + 3*A**8 - 2*A**4 + 4 - 2*A**-4 + 3*A**-8 - A**-12,

    "+_curl": -A**3,
    "-_curl": -A**-3,
    "r2_unlink": -A**2 - A**-2,

    "+_r3_top_ou": A**-7 + A,
    "+_r3_bottom_uo": A**-7 + A,
    "-_r3_top_ou": A**7 + A**-1,
    "-_r3_bottom_uo": A**7 + A**-1
}

# One outgoing (node index, port index) seed per oriented component.
# Really only truly relevant for Jones polynomials of links.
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


EXPECTED_JONES = {
    "unknot": 1,
    "two_component_unlink": -T**r(1, 2) - T**r(-1, 2),
    
    "3_1": - T**-4 + T**-3 + T**-1,
    "4_1": T**2 + T**-2 - T - T**-1 + 1,
    "5_1": - T**-7 + T**-6 - T**-5 + T**-4 + T**-2,
    "L2a1": - T **r(-1, 2) - T**r(-5, 2),
    "L4a1": - T**r(-9, 2) - T**r(-5, 2) + T**r(-3, 2) - T**r(-1, 2),
    "L6a4": - T**3 - T**-3 + 3*T**2 + 3*T**-2 - 2*T - 2*T**-1 + 4,

    "+_curl": 1,
    "-_curl": 1,
    "r2_unlink": -T**r(1, 2) - T**r(-1, 2),

    "+_r3_top_ou": -T**r(-1, 2) - T**r(-5, 2),
    "+_r3_bottom_uo": -T**r(-1, 2) - T**r(-5, 2),
    "-_r3_top_ou": -T**r(-1, 2) - T**r(-5, 2),
    "-_r3_bottom_uo": -T**r(-1, 2) - T**r(-5, 2)
}


# Knot Atlas entries from the Rolfsen table, using its a-z normalization:
# https://katlas.org/wiki/3_1
# https://katlas.org/wiki/4_1
# https://katlas.org/wiki/5_1
EXPECTED_HOMFLYPT = {
    "unknot": 1,
    "3_1": -A**4 + A**2 * Z**2 + 2 * A**2,
    "4_1": A**2 + A**-2 - Z**2 - 1,
    "5_1": -A**6 * Z**2 - 2 * A**6 + A**4 * Z**4
           + 4 * A**4 * Z**2 + 3 * A**4,
}


EXPECTED_YOKOTA = {
    "r5": -A**6 - 2 * A**2 - 2 * A**-2 - A**-6
}