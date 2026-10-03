from itertools import product

from sympy import Add, Matrix, Rational, expand, kronecker_product, symbols


A, T, Z, DELTA = symbols('A, T, Z, DELTA')
HOMFLY_UNLINK = (A - A**-1) / Z

M = Matrix([[DELTA, -1], [-1, DELTA]])


class edge:
    """An arc segment whose endpoints are crossings or graph vertices."""

    def __init__(self, label):
        self.label = label

    def __repr__(self):
        return f"edge({self.label!r})"


class node:
    """
    Allows for the creation of a node in the diagram of a TopologicalGraph,
    which is a diagram of a topological 4-regular graph.
    
    The current implementation requires any diagram to be drawn such that each
    vertex/crossing locally has incident edges at the NE, NW, SW, SE quadrants
    relative to the center, mirroring the four quadrants in R^2. As such, this
    representation is basically an extended *planar code* that captures the beha-
    vior of vertices as well. It does not choose an orientation for any link
    component.
    
    "crossing" takes a boolean (or None). This encodes which strand passes over
    at a crossing, or specifies that the node is a vertex.
     -> True: The NE-SW pair goes OVER the NW-SE pair.
     -> False: The opposite crossing.
     -> None: A vertex.

    Note there are also two types of vertex resolutions specified, which repla-
    ces any vertex by removing a small circular neighborhood, and replacing with
    0/infinity tangles. The orientation of this resolution will be canonically
    chosen as the NW strand.
    """
    ALLOWABLE_TYPES = frozenset(['crossing', 'vertex'])
    RES_TYPES = frozenset(['0', 'inf'])

    PAIRINGS = {
        "0": ((0,1), (2,3)),
        "inf": ((0,3), (1,2),)
    }

    Pairing = tuple[tuple[int, int], tuple[int, int]]

    def __init__(self, label, incident_edges: list[edge], node_type: str, crossing: bool=None):
        self.label = label
        self.incident_edges = tuple(incident_edges)
        self.node_type = node_type
        self.crossing = crossing

        if node_type not in self.ALLOWABLE_TYPES:
            raise TypeError(
                f'Node_type must be "crossing" or "vertex"; was given {node_type}'
            )
        
        if len(incident_edges) != 4:
            raise ValueError(
                ('Every node must have 4 incident_edges.\n' +
                f'Got {len(incident_edges)} incident edges instead;\n' +
                f'incident_edges: {incident_edges}')
            )

        if node_type == 'vertex':
            if crossing is not None:
                raise ValueError(
                    ('A crossing type of None must correspond with a node_type of "vertex".\n'+
                    f'Got {node_type} instead.')
                )
        elif type(crossing) is not bool:
            raise ValueError(
                ('A crossing type of boolean type must correspond with a node_type of "crossing".\n'+
                f'Got {node_type} instead.')
            )

        self.possible_crossings = ((self.incident_edges[0], self.incident_edges[2]),
                                   (self.incident_edges[1], self.incident_edges[3]))

    def v_res(self, res_type: str) -> Pairing:
        if self.node_type != 'vertex':
            raise ValueError(
                'Vertex resolution must be for "vertex"-type nodes only.'
            )

        if res_type not in self.RES_TYPES:
            raise ValueError(('"res_type" must be one of 0, inf.\n'+
                              f'Got {res_type} instead.'))

        return self.PAIRINGS[res_type]

    def c_res(self) -> tuple[Pairing, Pairing]:
        if self.node_type != 'crossing':
            raise ValueError(
                'Crossing resolution must be for "crossing"-type nodes only.'
            )

        if not self.crossing:
            return self.PAIRINGS['0'], self.PAIRINGS['inf']

        return self.PAIRINGS['inf'], self.PAIRINGS['0']
        

class TopologicalGraph:
    """
    A diagram of a topological four-regular graph.

    Each ``edge`` is one indivisible segment between two crossings or graph
    vertices. Reuse the same edge object at its two incident node positions.
    A resolution joins pairs of these segments using union-find; the resulting
    equivalence classes are the components of the resolved diagram.

    Due to this construction, this package cannot represent a knot, link, or
    topological 4-regular graph with no vertices or crossings on initialization.
    So to model the unknot or unlink, it is necessary to do so indirectly, by
    representing those as *resolutions* of TopologicalGraphs with at least one
    vertex or crossing.

    Note this is a pretty hefty package, and may be difficult to parse due to
    the huge amount of information needed to represent each graph. However, we 
    hope the implementation is reasonably clear. Docstrings have been added as 
    a result.
    """

    OPPOSITE_PORT = (2, 3, 0, 1)
    PORT_VECTOR = (
        (1, 1),    # NE
        (-1, 1),   # NW
        (-1, -1),  # SW
        (1, -1),   # SE
    )

    # ================================================================= #
    #                                                                   #
    #                           INITIALIZATION                          #
    #                                                                   #
    # ================================================================= #

    def __init__(self, node_list: list[node]):
        self.node_list = tuple(node_list)
        self.vertex_list = [node for node in self.node_list
                            if node.node_type == 'vertex']
        self.vertex_number = len(self.vertex_list)
        self.crossing_list = [node for node in self.node_list
                              if node.node_type == 'crossing']
        self.crossing_number = len(self.crossing_list)

        self.edge_set = set()
        for diagram_node in self.node_list:
            self.edge_set.update(diagram_node.incident_edges)

        self.edge_parent = {e: e for e in self.edge_set}
        self.edge_sizes = {e: 1 for e in self.edge_set}

        self.planar_code = {}

    @classmethod
    def from_node_spec(cls, node_spec):
        """Build a closed graph diagram from indexed node data.

        Each entry in ``node_spec`` is a pair consisting of four segment
        indices in ``(NE, NW, SW, SE)`` order and a crossing value. ``True``
        means the NE-SW strand passes over the NW-SE strand, ``False`` means
        the opposite, and ``None`` makes the node a graph vertex. Segment
        indices must be contiguous from zero, and every segment must occur
        exactly twice across the diagram.
        """
        node_spec = tuple(node_spec)
        if not node_spec:
            raise ValueError("node_spec must contain at least one node.")

        parsed_spec = []
        segment_counts = {}
        for node_idx, entry in enumerate(node_spec):
            try:
                incident_indices, crossing = entry
            except (TypeError, ValueError) as error:
                raise ValueError(
                    "Each node specification must be an "
                    "(incident_indices, crossing) pair."
                ) from error

            incident_indices = tuple(incident_indices)
            if len(incident_indices) != 4:
                raise ValueError(
                    f"Node {node_idx} must have four segment indices."
                )
            if crossing is not None and type(crossing) is not bool:
                raise TypeError(
                    f"Node {node_idx} must use True, False, or None as its "
                    "crossing value."
                )
            for segment_idx in incident_indices:
                if type(segment_idx) is not int or segment_idx < 0:
                    raise TypeError(
                        "Segment indices must be non-negative integers."
                    )
                segment_counts[segment_idx] = (
                    segment_counts.get(segment_idx, 0) + 1
                )
            parsed_spec.append((incident_indices, crossing))

        expected_indices = set(range(max(segment_counts) + 1))
        if set(segment_counts) != expected_indices:
            raise ValueError("Segment indices must be contiguous from zero.")

        invalid_counts = {
            segment_idx: count
            for segment_idx, count in segment_counts.items()
            if count != 2
        }
        if invalid_counts:
            raise ValueError(
                "Every segment must occur exactly twice; "
                f"got occurrence counts {invalid_counts}."
            )

        segments = [edge(segment_idx) for segment_idx in range(len(expected_indices))]
        node_list = [
            node(
                node_idx,
                [segments[segment_idx] for segment_idx in incident_indices],
                "vertex" if crossing is None else "crossing",
                crossing,
            )
            for node_idx, (incident_indices, crossing) in enumerate(parsed_spec)
        ]
        return cls(node_list)


    # ================================================================= #
    #                                                                   #
    #                         EDGE SET UNIONFIND                        #
    #                                                                   #
    # ================================================================= #.
    """
    The following three methods act on the edge_set. This is basically a
    convenient way to represent resolutions as merging/equating edges
    with another.
    """
    def edge_find(self, e):
        while e != self.edge_parent[e]:
            self.edge_parent[e] = self.edge_parent[self.edge_parent[e]]
            e = self.edge_parent[e]

        return e

    def edge_union(self, a, b):
        a, b = self.edge_find(a), self.edge_find(b)
        if a == b:
            return
        if self.edge_sizes[a] < self.edge_sizes[b]:
            a, b = b, a
        self.edge_parent[b] = a
        self.edge_sizes[a] += self.edge_sizes[b]
        self.edge_find(b)

    def edge_class_size(self, a):
        return self.edge_sizes[self.edge_find(a)]

    

    def copy(self):
        """Copy the graph, including its current resolution state."""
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
            label: {
                "strands": entry["strands"].copy(),
                "sign": entry["sign"],
            }
            for label, entry in self.planar_code.items()
        }

        return new

    def component_count(self):
        """Return the number of components in the current resolved state."""
        return len({self.edge_find(e) for e in self.edge_set})


    # ================================================================= #
    #                                                                   #
    #                        PLANAR CODES (PROPER)                      #
    #                                                                   #
    # ================================================================= #

    def assign_planar_code(self, orientation):
        """Assign the oriented planar code and return it.

        ``orientation`` contains one outgoing ``(node_index, port_index)`` seed
        for each link component.  At every crossing, the local picture is
        rotated until its two outgoing strands occupy the NE and NW ports.  The
        four segment labels are then recorded in ``(NE, NW, SW, SE)`` order,
        keyed by the crossing label.  Each entry also stores an explicit
        Boolean sign: ``True`` when the normalized NE strand is the
        over-strand, and ``False`` when the normalized NW strand is the
        over-strand.

        This representation is defined only for links: graph vertices do not
        have an over-/under-crossing or an induced crossing sign.
        """
        if self.vertex_number:
            raise ValueError(
                "Planar code assignment requires a link with no graph vertices."
            )

        crossing_labels = [crossing.label for crossing in self.crossing_list]
        try:
            labels_are_unique = len(set(crossing_labels)) == len(crossing_labels)
        except TypeError as error:
            raise TypeError("Crossing labels must be hashable.") from error
        if not labels_are_unique:
            raise ValueError("Crossing labels must be unique.")

        outgoing_ports = self._outgoing_ports(orientation)
        planar_code = {}

        for node_index, crossing in enumerate(self.node_list):
            first_port = next((port for port in range(4)
                               if (node_index, port) in outgoing_ports
                               and (node_index, (port + 1) % 4) in outgoing_ports),
                               None,
            )

            if first_port is None:
                raise RuntimeError(
                    f"Could not place the outgoing strands of crossing "
                    f"{crossing.label!r} in the NE and NW positions."
                )

            ports = tuple((first_port + offset) % 4 for offset in range(4))
            over_ports = (0, 2) if crossing.crossing else (1, 3)
            planar_code[crossing.label] = {
                "strands": [
                    crossing.incident_edges[port].label for port in ports
                ],
                "sign": first_port in over_ports,
            }

        self.planar_code = planar_code
        return self.planar_code

    def crossing_swap(self, crossing):
        """Return a new graph with one oriented crossing swapped.

        ``crossing`` is a crossing label already present in the assigned planar
        code.  The returned graph has both the crossing's over/under choice and
        its explicit planar-code sign flipped.  Its normalized
        ``(NE, NW, SW, SE)`` strand order remains fixed, and this graph is not
        modified.

        A planar code cannot be created here without silently choosing an
        orientation, so callers must first use ``assign_planar_code`` with one
        explicit seed per link component.
        """
        if not self.planar_code:
            raise ValueError(
                "Assign a planar code with an explicit orientation before "
                "swapping a crossing."
            )
        try:
            self.planar_code[crossing]
        except (KeyError, TypeError) as error:
            raise ValueError(
                f"{crossing!r} is not a crossing in self.planar_code."
            ) from error

        node_index, target_crossing = next(
            (index, diagram_node)
            for index, diagram_node in enumerate(self.node_list)
            if diagram_node.label == crossing
        )
        swapped_crossing = node(
            target_crossing.label,
            target_crossing.incident_edges,
            "crossing",
            not target_crossing.crossing,
        )

        swapped_graph = self.copy()
        swapped_nodes = list(swapped_graph.node_list)
        swapped_nodes[node_index] = swapped_crossing
        swapped_graph.node_list = tuple(swapped_nodes)
        swapped_graph.crossing_list = [
            swapped_crossing if item is target_crossing else item
            for item in swapped_graph.crossing_list
        ]
        swapped_graph.planar_code[crossing]["sign"] = not (
            swapped_graph.planar_code[crossing]["sign"]
        )
        return swapped_graph

    def zero_crossing_resolution(self, crossing):
        """Replace an oriented crossing locally with strands facing
        vertically upwards. Create a new TopologicalGraph object
        associated with this method."""
        if not self.planar_code:
            raise ValueError(
                "Assign a planar code with an explicit orientation before "
                "resolving a crossing."
            )
        try:
            strand_labels = self.planar_code[crossing]["strands"]
        except (KeyError, TypeError) as error:
            raise ValueError(
                f"{crossing!r} is not a crossing in self.planar_code."
            ) from error

        target_crossing = next(
            diagram_node
            for diagram_node in self.crossing_list
            if diagram_node.label == crossing
        )
        incident_edges = target_crossing.incident_edges
        first_port = next(
            port
            for port in range(4)
            if all(
                incident_edges[(port + offset) % 4].label == strand_labels[offset]
                for offset in range(4)
            )
        )
        strands = tuple(
            incident_edges[(first_port + offset) % 4] for offset in range(4)
        )

        resolved_graph = self.copy()
        resolved_graph.edge_union(strands[2], strands[1])
        resolved_graph.edge_union(strands[3], strands[0])
        resolved_graph.crossing_list.remove(target_crossing)
        resolved_graph.crossing_number -= 1
        del resolved_graph.planar_code[crossing]
        return resolved_graph

    # ================================================================= #
    #                                                                   #
    #                        COMPUTING RESOLUTIONS                      #
    #                                                                   #
    # ================================================================= #


    def crossing_resolution(self, crossing_idx: int):
        """
        Generate a resolution of the crossing_idx crossing in self.crossing_list.

        Returns two copies of the TopologicalGraph, the first link corresponding
        to the resolution multiplied by A, and the second link corresponding to the
        resolution multiplied by A^{-1}, in the skein relation of the bracket
        polynomial.
        """

        if crossing_idx not in range(0, self.crossing_number):
            raise ValueError(
                'crossing_idx out of range.\n'
                f'Expected crossing_idx in [0, {self.crossing_number}); got {crossing_idx} instead.'
            )

        target_crossing = self.crossing_list[crossing_idx]

        first, second = self.copy(), self.copy()
        first_res, second_res = target_crossing.c_res()

        for i, j in first_res:
            first.edge_union(
                target_crossing.incident_edges[i],
                target_crossing.incident_edges[j],
            )

        for i, j in second_res:
            second.edge_union(
                target_crossing.incident_edges[i],
                target_crossing.incident_edges[j],
            )

        first.crossing_number -= 1
        second.crossing_number -= 1

        first.crossing_list.remove(target_crossing)
        second.crossing_list.remove(target_crossing)

        return first, second


    def vertex_resolution(self, bitstring: str):
        """
        Generate a vertex resolution according to a particular bitstring.
        
        A bitstring completely encodes the vertex resolutions of a graph, where
        bits are ordered in a way that respects node_list. The 0-bit corresponds
        to a 0-tangle, while the 1-bit correspondings to an infinity-tangle. 
        
        In more pictorial terms, remove a small neighborhood around each i-th vertex
        in the i-th bit in the bitstring, counting the bits from the left of the
        bitstring. For a 0-bit, replace the neighborhood with a 0-tangle (two hori-
        zontal lines); for a 1-bit, replace the neighborhood with an infinity-tangle
        (two vertical lines).

        The resolution does NOT modify the original TopologicalGraph, and instead
        creates a copy of the unresolved TopologicalGraph.
        """

        if len(bitstring) != self.vertex_number:
            raise ValueError(
                f"Expected {self.vertex_number} bits; got {len(bitstring)} instead."
            )
        if any(bit not in ('0','1') for bit in bitstring):
            raise ValueError('bitstring must contain only "0" and "1".')

        resolved_graph = self.copy()

        bitstring = ['0' if bit == '0' else 'inf' for bit in bitstring]

        for bit, node in list(zip(bitstring, resolved_graph.vertex_list)):
            pairings = node.v_res(bit)

            for i, j in pairings:
                resolved_graph.edge_union(
                    node.incident_edges[i], node.incident_edges[j]
                )

        resolved_graph.vertex_list = []
        resolved_graph.vertex_number = 0

        return resolved_graph


    # ================================================================= #
    #                                                                   #
    #                        COMPUTING INVARIANTS                       #
    #                                                                   #
    # ================================================================= #


    def bracket_polynomial(self):
        """
        Compute the bracket polynomial of a TopologicalGraph with no outlying
        vertices - i.e. a fully vertex-resolved graph, i.e. a link.

        The result is returned as a fully expanded Laurent polynomial in A.
        Tested against many known examples.
        """
        if self.vertex_number > 0:
            raise ValueError(
                'The bracket polynomial only accepts TopologicalGraphs with 0 vertices;\n'+
                f'Got {self.vertex_number} instead.'
            )

        return expand(self._bracket_polynomial())

    def _bracket_polynomial(self):
        """Build the recursive bracket expression before final expansion."""

        if self.crossing_number == 0:
            components = self.component_count()

            return (-A**2 - A**-2)**(components-1)

        first, second = self.crossing_resolution(0)

        return (
            A * first._bracket_polynomial()
            + A**(-1) * second._bracket_polynomial()
        )


    """
    This method requires a choice of crossing, and a choice of outgoing edge, per component 
    to begin assigning an orientation to a knot or link. This method essentially follows the 
    edges to successive nodes until it reaches the same edge from before. At each crossing, 
    this assigns directions for each of its two out-going edges. This done for each component
    until every node gets this data.
    
    This is used to compute the writhe of a knot / link, to turn the bracket polynomial 
    into a Jones polynomial.

    The method returns a set of (int, int) pairs - (node_index, port_index). Each node_index
    therefore receives two tuples, each containing a different port_index.
    """
    def _outgoing_ports(self, orientation):
        """Propagate one outgoing port seed through each link component.

        Seeds are ``(node_index, port_index)`` pairs, with ports ordered as
        ``(NE, NW, SW, SE)``. Exactly one seed is required per component.
        """
        if any(n.node_type != "crossing" for n in self.node_list):
            raise ValueError("Writhe requires a link with no graph vertices.")

        endpoints = {}
        for node_index, diagram_node in enumerate(self.node_list):
            for port_index, incident_edge in enumerate(diagram_node.incident_edges):
                endpoints.setdefault(incident_edge, []).append((node_index, port_index))

        invalid = {edge: len(ports) for edge, ports in endpoints.items()
                   if len(ports) != 2}
        if invalid:
            raise ValueError(
                "Every edge must have exactly two endpoints to orient a link; "
                f"got endpoint counts {invalid}."
            )

        mates = {}
        for first, second in endpoints.values():
            mates[first], mates[second] = second, first

        seeds = tuple(tuple(seed) for seed in orientation)
        if any(len(seed) != 2 or any(type(i) is not int for i in seed)
               for seed in seeds):
            raise TypeError(
                "Each orientation seed must be an integer "
                "(node_index, port_index) pair."
            )

        used, outgoing_ports = set(), set()
        for seed in seeds:
            if seed not in mates:
                raise ValueError(f"{seed} is not a port in this diagram.")
            if seed in used:
                raise ValueError(
                    f"{seed} belongs to an already oriented component."
                )

            outgoing = seed
            while True:
                outgoing_ports.add(outgoing)
                incoming = mates[outgoing]
                used.update((outgoing, incoming))
                outgoing = (incoming[0], self.OPPOSITE_PORT[incoming[1]])
                if outgoing == seed:
                    break

        if used != set(mates):
            raise ValueError(
                "orientation must contain exactly one outgoing port seed for "
                "every link component."
            )

        return outgoing_ports
    

    def writhe(self, orientation):
        """Return the writhe for an explicitly oriented link diagram.

        ``orientation`` supplies one outgoing ``(node_index, port_index)`` seed
        per component, using port order ``(NE, NW, SW, SE)``. At a positive
        crossing, rotating the outgoing edges upward makes the over-strand run
        from SW to NE. Equivalently, the determinant of the over- and
        under-strand outgoing tangent vectors is positive.
        """
        if self.vertex_number > 0:
            raise ValueError("Writhe requires a link with no graph vertices.")
        if self.crossing_number == 0:
            return 0

        outgoing_ports = self._outgoing_ports(orientation)
        writhe = 0

        for node_index, crossing in enumerate(self.node_list):
            if crossing.crossing:
                over_pair = (0, 2)
                under_pair = (1, 3)
            else:
                over_pair = (1, 3)
                under_pair = (0, 2)

            over_port = next(
                port for port in over_pair
                if (node_index, port) in outgoing_ports
            )
            under_port = next(
                port for port in under_pair
                if (node_index, port) in outgoing_ports
            )
            over_x, over_y = self.PORT_VECTOR[over_port]
            under_x, under_y = self.PORT_VECTOR[under_port]
            determinant = over_x * under_y - over_y * under_x
            writhe += 1 if determinant > 0 else -1

        return writhe

    def jones_polynomial(self, orientation):
        """Return the Jones polynomial of an explicitly oriented link.

        The Kauffman bracket is corrected by ``(-A**3)**(-writhe)`` and then
        the exact substitution ``A = T**(-1/4)`` is applied.

        Note that the Jones polynomial of a single-component link (knot) is
        independent of orientation choice, but this is not necessarily true
        for links. The orientation for test links is in diagram_fixtures.py,
        and has been manually verified for a few examples.
        """
        writhe = self.writhe(orientation)
        normalized_bracket = expand(
            (-A**3) ** (-writhe) * self.bracket_polynomial()
        )
        return expand(
            normalized_bracket.subs(A, T ** Rational(-1, 4))
        )

    def homflypt(self):
        """Return the HOMFLYPT polynomial of an explicitly oriented link.

        The convention is ``A*P(L+) - A**-1*P(L-) = Z*P(L0)`` with
        ``P(unknot) = 1``. Call ``assign_planar_code`` first when crossings
        remain. Knot values have been checked against the Rolfsen table; link
        values have not yet been independently verified because they depend on
        the relative orientation of their components.
        """
        if self.vertex_number:
            raise ValueError(
                "HOMFLYPT requires a link with no unresolved graph vertices."
            )
        if self.crossing_number and len(self.planar_code) != self.crossing_number:
            raise ValueError(
                "Assign a planar code with an explicit orientation before "
                "computing HOMFLYPT."
            )

        return expand(self._homflypt())

    def _homflypt(self):
        """Build a terminating descending-diagram skein expression."""
        bad_crossing, component_count = self._homflypt_bad_crossing()
        if bad_crossing is None:
            return HOMFLY_UNLINK ** (component_count - 1)

        positive = self.planar_code[bad_crossing]["sign"]
        switched = self.crossing_swap(bad_crossing)._homflypt()
        smoothed = self.zero_crossing_resolution(bad_crossing)._homflypt()
        if positive:
            return A**-2 * switched + A**-1 * Z * smoothed
        return A**2 * switched - A * Z * smoothed

    def _homflypt_bad_crossing(self):
        """Return the first under-first crossing and the current component count."""
        if not self.crossing_number:
            return None, self.component_count()

        crossing_order = {
            crossing.label: index
            for index, crossing in enumerate(self.crossing_list)
        }
        crossings = {crossing.label: crossing for crossing in self.crossing_list}
        ports_by_root = {}

        for label, crossing in crossings.items():
            strand_labels = self.planar_code[label]["strands"]
            incident_edges = crossing.incident_edges
            first_port = next(
                port
                for port in range(4)
                if all(
                    incident_edges[(port + offset) % 4].label
                    == strand_labels[offset]
                    for offset in range(4)
                )
            )
            order = crossing_order[label]
            for port in range(4):
                diagram_port = (first_port + port) % 4
                root = self.edge_find(incident_edges[diagram_port])
                ports_by_root.setdefault(root, []).append((order, port))

        mates = {}
        for endpoints in ports_by_root.values():
            if len(endpoints) != 2:
                raise ValueError(
                    "Every oriented arc must have exactly two active endpoints."
                )
            first, second = endpoints
            mates[first], mates[second] = second, first

        labels = [crossing.label for crossing in self.crossing_list]
        unseen = {(order, port) for order in range(len(labels)) for port in (0, 1)}
        seen_crossings = set()
        active_components = 0

        while unseen:
            active_components += 1
            current = min(unseen)
            while current in unseen:
                unseen.remove(current)
                incoming_order, incoming_port = mates[current]
                outgoing_port = incoming_port - 2
                label = labels[incoming_order]

                if label not in seen_crossings:
                    seen_crossings.add(label)
                    positive = self.planar_code[label]["sign"]
                    if (outgoing_port == 0) != positive:
                        return label, 0

                current = (incoming_order, outgoing_port)

        closed_components = len(
            {self.edge_find(e) for e in self.edge_set} - set(ports_by_root)
        )
        return None, active_components + closed_components


    def yokota(self):
        """Compute the Yokota invariant from all binary vertex resolutions.

        The bracket vector is ordered lexicographically by its resolution
        bitstrings (``00...0`` through ``11...1``). The middle matrix is the
        corresponding Kronecker power of ``M``. With no vertices, this reduces
        to the bracket times its image under ``A -> A**-1``.

        Return an expanded Laurent sum in A, with DELTA evaluated as
        -A**2 - A**-2 and terms stored in descending exponent order.
        """
        central_M = Matrix([[1]])
        for _ in range(self.vertex_number):
            central_M = kronecker_product(central_M, M)

        bracket_polynomials = []
        for bits in product("01", repeat=self.vertex_number):
            resolved_graph = self.vertex_resolution("".join(bits))
            bracket_polynomials.append(resolved_graph.bracket_polynomial())

        mirror_bracket_polynomials = [
            polynomial.subs(A, A**-1)
            for polynomial in bracket_polynomials
        ]

        bracket_vector = Matrix([bracket_polynomials])
        mirror_bracket_vector = Matrix(mirror_bracket_polynomials)
        result = bracket_vector * central_M * mirror_bracket_vector
        polynomial = expand(result[0, 0].subs(DELTA, -A**2 - A**-2))
        terms = sorted(Add.make_args(polynomial),
                       key=lambda term: term.as_powers_dict().get(A, 0),
                       reverse=True)
        return Add(*terms, evaluate=False) if len(terms) > 1 else polynomial
