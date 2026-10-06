"""Four-regular diagram data and resolution bookkeeping."""


class edge:
    """One arc segment between consecutive diagram nodes."""

    def __init__(self, label):
        self.label = label

    def __repr__(self):
        return f"edge({self.label!r})"


class node:
    """A crossing or vertex with ports ordered NE, NW, SW, SE."""

    ALLOWABLE_TYPES = frozenset({"crossing", "vertex"})
    RES_TYPES = frozenset({"0", "inf"})
    PAIRINGS = {
        "0": ((0, 1), (2, 3)),
        "inf": ((0, 3), (1, 2)),
    }

    def __init__(
        self,
        label,
        incident_edges: list[edge],
        node_type: str,
        crossing: bool | None = None,
    ):
        if node_type not in self.ALLOWABLE_TYPES:
            raise TypeError(
                f'Node_type must be "crossing" or "vertex"; was given {node_type}'
            )
        if len(incident_edges) != 4:
            raise ValueError(
                f"Every node must have 4 incident_edges; got {len(incident_edges)}: "
                f"{incident_edges}"
            )
        if node_type == "vertex" and crossing is not None:
            raise ValueError("A vertex must have crossing=None.")
        if node_type == "crossing" and type(crossing) is not bool:
            raise ValueError("A crossing must have a Boolean crossing value.")

        self.label = label
        self.incident_edges = tuple(incident_edges)
        self.node_type = node_type
        self.crossing = crossing
        self.possible_crossings = (
            (self.incident_edges[0], self.incident_edges[2]),
            (self.incident_edges[1], self.incident_edges[3]),
        )

    def v_res(self, resolution: str):
        if self.node_type != "vertex":
            raise ValueError('Vertex resolution requires a "vertex" node.')
        try:
            return self.PAIRINGS[resolution]
        except KeyError as error:
            raise ValueError('resolution must be "0" or "inf".') from error

    def c_res(self):
        if self.node_type != "crossing":
            raise ValueError('Crossing resolution requires a "crossing" node.')
        first, second = self.PAIRINGS["0"], self.PAIRINGS["inf"]
        return (second, first) if self.crossing else (first, second)


class Diagram:
    """Mutable resolution state for a four-regular diagram."""

    OPPOSITE_PORT = (2, 3, 0, 1)

    def __init__(self, node_list: list[node]):
        self.node_list = tuple(node_list)
        self.vertex_list = [item for item in self.node_list if item.node_type == "vertex"]
        self.crossing_list = [item for item in self.node_list if item.node_type == "crossing"]
        self.vertex_number = len(self.vertex_list)
        self.crossing_number = len(self.crossing_list)
        self.edge_set = {
            segment
            for item in self.node_list
            for segment in item.incident_edges
        }
        self.edge_parent = {segment: segment for segment in self.edge_set}
        self.edge_sizes = {segment: 1 for segment in self.edge_set}
        self.planar_code = {}

    @classmethod
    def from_node_spec(cls, node_spec):
        """Build a closed diagram from ``((NE, NW, SW, SE), crossing)`` entries."""
        node_spec = tuple(node_spec)
        if not node_spec:
            raise ValueError("node_spec must contain at least one node.")

        parsed, counts = [], {}
        for node_index, entry in enumerate(node_spec):
            try:
                indices, crossing = entry
            except (TypeError, ValueError) as error:
                raise ValueError(
                    "Each node specification must be an (incident_indices, crossing) pair."
                ) from error
            indices = tuple(indices)
            if len(indices) != 4:
                raise ValueError(f"Node {node_index} must have four segment indices.")
            if crossing is not None and type(crossing) is not bool:
                raise TypeError(
                    f"Node {node_index} must use True, False, or None as its crossing value."
                )
            for index in indices:
                if type(index) is not int or index < 0:
                    raise TypeError("Segment indices must be non-negative integers.")
                counts[index] = counts.get(index, 0) + 1
            parsed.append((indices, crossing))

        expected = set(range(max(counts) + 1))
        if set(counts) != expected:
            raise ValueError("Segment indices must be contiguous from zero.")
        invalid = {index: count for index, count in counts.items() if count != 2}
        if invalid:
            raise ValueError(
                f"Every segment must occur exactly twice; got occurrence counts {invalid}."
            )

        segments = [edge(index) for index in range(len(expected))]
        return cls([
            node(
                node_index,
                [segments[index] for index in indices],
                "vertex" if crossing is None else "crossing",
                crossing,
            )
            for node_index, (indices, crossing) in enumerate(parsed)
        ])

    def edge_find(self, segment):
        while segment != self.edge_parent[segment]:
            self.edge_parent[segment] = self.edge_parent[self.edge_parent[segment]]
            segment = self.edge_parent[segment]
        return segment

    def edge_union(self, first, second):
        first, second = self.edge_find(first), self.edge_find(second)
        if first == second:
            return
        if self.edge_sizes[first] < self.edge_sizes[second]:
            first, second = second, first
        self.edge_parent[second] = first
        self.edge_sizes[first] += self.edge_sizes[second]

    def edge_class_size(self, segment):
        return self.edge_sizes[self.edge_find(segment)]

    def copy(self):
        """Copy the diagram, including its current union-find resolution state."""
        new = object.__new__(type(self))
        new.node_list = self.node_list
        new.edge_set = self.edge_set.copy()
        new.edge_parent = self.edge_parent.copy()
        new.edge_sizes = self.edge_sizes.copy()
        new.vertex_list = self.vertex_list.copy()
        new.vertex_number = self.vertex_number
        new.crossing_list = self.crossing_list.copy()
        new.crossing_number = self.crossing_number
        new.planar_code = {
            label: {"strands": entry["strands"].copy(), "sign": entry["sign"]}
            for label, entry in self.planar_code.items()
        }
        return new

    def component_count(self):
        return len({self.edge_find(segment) for segment in self.edge_set})

    def crossing_resolution(self, crossing_index: int):
        if crossing_index not in range(self.crossing_number):
            raise ValueError(
                f"crossing_idx must be in [0, {self.crossing_number}); got {crossing_index}."
            )
        target = self.crossing_list[crossing_index]
        branches = self.copy(), self.copy()
        for branch, pairing in zip(branches, target.c_res()):
            for first, second in pairing:
                branch.edge_union(
                    target.incident_edges[first], target.incident_edges[second]
                )
            branch.crossing_list.remove(target)
            branch.crossing_number -= 1
        return branches

    def vertex_resolution(self, bitstring: str):
        if len(bitstring) != self.vertex_number:
            raise ValueError(
                f"Expected {self.vertex_number} bits; got {len(bitstring)} instead."
            )
        if set(bitstring) - {"0", "1"}:
            raise ValueError('bitstring must contain only "0" and "1".')

        resolved = self.copy()
        for bit, vertex in zip(bitstring, resolved.vertex_list):
            for first, second in vertex.v_res("0" if bit == "0" else "inf"):
                resolved.edge_union(
                    vertex.incident_edges[first], vertex.incident_edges[second]
                )
        resolved.vertex_list = []
        resolved.vertex_number = 0
        return resolved
