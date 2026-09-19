class edge:
    def __init__(self, label):
        self.label = label

class node:
    """
    Allows for the creation of a node in the diagram of a TopologicalGraph,
    which is a diagram of a topological 4-regular graph.
    
    The current implementation requires any diagram to be drawn such that each
    vertex/crossing locally has incident edges at the NE, NW, SW, SE quadrants
    relative to the center, mirroring the four quadrants in R^2.
    
    The list of incident edges must be passed to a node following these cardi-
    nal directions. Otherwise, there is no guarantee the node will be represen-
    tative of the graph diagram in mind. 

    crossings takes a boolean, either True of False, (or None). This encodes an
    orientation at any crossing. 
     -> True: The NE-SW pair goes OVER the NW-SE pair.
     -> False: The opposite crossing.
     -> None: A vertex.

    Note there are also two types of vertex resolutions specified, which repla-
    ces any vertex by removing a small circular neighborhood, and replcing with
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

        if crossing is None:
            self.relations = tuple(incident_edges)
        elif crossing:
            self.relations = self.possible_crossings
        else:
            flipped_crossing = self.possible_crossings[1], self.possible_crossings[0]
            self.relations = flipped_crossing

    def v_res(self, res_type: str) -> tuple[Pairing, Pairing]:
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
    from itertools import permutations
    """
    Allows for the creation of a topological 4-regular graph diagram.
    Also allows for the creation of the 0-vertex cases (regular links).
    The primary use case for this class is generating the vertex resolutions
    lutions of the graph, and crossing resolutions of the resulting link.
    This allows for the computation of the bracket polynomial of all of the 
    resolved links. 

    Note that any resolution is an identification of two pairs of edges for
    the four incident edges of a vertex/crossing. The class accomplishes
    this via a simple union-find method, credits to Princeton University's 
    Algorithms class website, linked here:

    (https://algs4.cs.princeton.edu/code/javadoc/edu/princeton/cs/algs4/UF.html).

    """
    class UnionFind:
        def __init__(self, edge_set):
            self.edge_set = edge_set
            self.parent = {e: e for e in edge_set}
            self.size = {e: 1 for e in edge_set}

        def find(self, e):
            while e != self.parent[e]:
                self.parent[e] = self.parent[self.parent[e]]
                e = self.parent[e]
            return e

        def union(self, a, b):
            a, b = self.find(a), self.find(b)
            if a == b:
                return
            if self.size[a] < self.size[b]:
                a, b = b, a
            self.parent[b] = a
            self.size[a] += self.size[b]

        def size(self, a):
            return self.size(self.find(a))

    def __init__(self, node_list: list[node]):
        self.node_list = node_list
        self.vertex_list = [node for node in self.node_list if node.node_type == 'vertex']
        self.vertex_number = len(self.vertex_list)
        self.crossing_list = [node for node in self.node_list if node.node_type == 'crossing']
        self.crossing_number = len(self.crossing_list)

        self.edge_set = set()
        for node in node_list:
            self.edge_set.update(node.incident_edges)

        self.edge_set_uf = self.UnionFind(self.edge_set)

    def bracket_polynomial(self, link):
        pass

    def vertex_resolution(self, bitstring: str):
        """
        Generate a vertex resolution according to a particular bitstring.
        
        A bitstring completely encodes the vertex resolutions of a graph, where
        bits are ordered in a way that respects node_list. The 0-bit corresponds
        to a 0-tangle, while the 1-bit correspondings to an infinity-tangle.

        The resolution does NOT modify the original TopologicalGraph, and instead 
        creates a copy of the unresolved TopologicalGraph.
        """

        if len(bitstring) != self.vertex_number:
            raise ValueError(
                f"Expected {self.vertex_number} bits; got {len(bitstring)} instead."
            )
        if any(bit not in ('0','1') for bit in bitstring):
            raise ValueError('bitstring must contain only "0" and "1".')

        resolved_graph = TopologicalGraph(self.node_list)

        bitstring = ['0' if bit == '0' else 'inf' for bit in bitstring]

        for bit, node in list(zip(bitstring, resolved_graph.vertex_list)):
            pairings = node.v_res(bit)

            for i, j in pairings:
                resolved_graph.edge_set_uf.union(
                    node.incident_edges[i], node.incident_edges[j]
                )

        return resolved_graph