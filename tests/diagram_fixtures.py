"""Link diagrams used by the invariant regression tests."""

from yokota import TopologicalGraph, edge, node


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
"""

LINK_DICTIONARY = {
    "unknot": _resolved_vertex_graph([0, 1, 1, 0]),
    "two_component_unlink": _resolved_vertex_graph([0, 0, 1, 1]),
    "positive_curl": TopologicalGraph.from_crossing_spec([
        ([1, 0, 0, 1], True),
    ]),
    "negative_curl": TopologicalGraph.from_crossing_spec([
        ([1, 0, 0, 1], False),
    ]),
    "r2_unlink": TopologicalGraph.from_crossing_spec([
        ([3, 1, 0, 2], True),
        ([2, 0, 1, 3], False),
    ]),
    "positive_hopf": TopologicalGraph.from_crossing_spec([
        ([3, 1, 0, 2], True),
        ([2, 0, 1, 3], True),
    ]),
    "negative_hopf": TopologicalGraph.from_crossing_spec([
        ([3, 1, 0, 2], False),
        ([2, 0, 1, 3], False),
    ]),
    "positive_trefoil": TopologicalGraph.from_crossing_spec([
        ([5, 2, 0, 3], True),
        ([3, 0, 1, 4], True),
        ([4, 1, 2, 5], True),
    ]),
    "negative_trefoil": TopologicalGraph.from_crossing_spec([
        ([5, 2, 0, 3], False),
        ([3, 0, 1, 4], False),
        ([4, 1, 2, 5], False),
    ]),
    "figure_eight": TopologicalGraph.from_crossing_spec([
        ([5, 1, 0, 2], True),
        ([2, 3, 6, 7], True),
        ([0, 1, 4, 3], False),
        ([5, 7, 6, 4], False),
    ]),
    "positive_cinquefoil": TopologicalGraph.from_crossing_spec([
        ([9, 4, 0, 5], True),
        ([5, 0, 1, 6], True),
        ([6, 1, 2, 7], True),
        ([7, 2, 3, 8], True),
        ([8, 3, 4, 9], True),
    ]),
    "negative_cinquefoil": TopologicalGraph.from_crossing_spec([
        ([9, 4, 0, 5], False),
        ([5, 0, 1, 6], False),
        ([6, 1, 2, 7], False),
        ([7, 2, 3, 8], False),
        ([8, 3, 4, 9], False),
    ]),
    "positive_solomon": TopologicalGraph.from_crossing_spec([
        ([7, 3, 0, 4], True),
        ([4, 0, 1, 5], True),
        ([5, 1, 2, 6], True),
        ([6, 2, 3, 7], True),
    ]),
    "borromean_rings": TopologicalGraph.from_crossing_spec([
        ([8, 2, 0, 3], False),
        ([11, 3, 4, 9], True),
        ([4, 0, 1, 5], False),
        ([9, 5, 6, 10], True),
        ([6, 1, 2, 7], False),
        ([10, 7, 8, 11], True),
    ]),
    "positive_t_3_4": TopologicalGraph.from_crossing_spec([
        ([11, 3, 0, 4], True),
        ([15, 4, 5, 12], True),
        ([5, 0, 1, 6], True),
        ([12, 6, 7, 13], True),
        ([7, 1, 2, 8], True),
        ([13, 8, 9, 14], True),
        ([9, 2, 3, 10], True),
        ([14, 10, 11, 15], True),
    ]),
    "r3_positive_left": TopologicalGraph.from_crossing_spec([
        ([4, 1, 0, 2], True),
        ([5, 2, 3, 5], True),
        ([3, 0, 1, 4], True),
    ]),
    "r3_positive_right": TopologicalGraph.from_crossing_spec([
        ([5, 3, 1, 4], True),
        ([1, 0, 0, 2], True),
        ([4, 2, 3, 5], True),
    ]),
    "r3_negative_left": TopologicalGraph.from_crossing_spec([
        ([4, 1, 0, 2], False),
        ([5, 2, 3, 5], False),
        ([3, 0, 1, 4], False),
    ]),
    "r3_negative_right": TopologicalGraph.from_crossing_spec([
        ([5, 3, 1, 4], False),
        ([1, 0, 0, 2], False),
        ([4, 2, 3, 5], False),
    ]),
}
