"""Orientation, planar-code, and oriented crossing operations."""

from .diagram import node


class OrientedLinkMixin:
    PORT_VECTOR = ((1, 1), (-1, 1), (-1, -1), (1, -1))

    def _outgoing_ports(self, orientation):
        """Propagate one outgoing ``(node, port)`` seed per link component."""
        if self.vertex_number:
            raise ValueError("Writhe requires a link with no graph vertices.")

        endpoints = {}
        for node_index, diagram_node in enumerate(self.node_list):
            for port, segment in enumerate(diagram_node.incident_edges):
                endpoints.setdefault(segment, []).append((node_index, port))
        invalid = {
            segment: len(ports)
            for segment, ports in endpoints.items()
            if len(ports) != 2
        }
        if invalid:
            raise ValueError(
                "Every edge must have exactly two endpoints to orient a link; "
                f"got endpoint counts {invalid}."
            )

        mates = {}
        for first, second in endpoints.values():
            mates[first], mates[second] = second, first

        seeds = tuple(tuple(seed) for seed in orientation)
        if any(
            len(seed) != 2 or any(type(index) is not int for index in seed)
            for seed in seeds
        ):
            raise TypeError(
                "Each orientation seed must be an integer (node_index, port_index) pair."
            )

        used, outgoing_ports = set(), set()
        for seed in seeds:
            if seed not in mates:
                raise ValueError(f"{seed} is not a port in this diagram.")
            if seed in used:
                raise ValueError(f"{seed} belongs to an already oriented component.")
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

    def assign_planar_code(self, orientation):
        """Normalize outgoing strands to NE/NW and record oriented signs."""
        if self.vertex_number:
            raise ValueError(
                "Planar code assignment requires a link with no graph vertices."
            )
        labels = [crossing.label for crossing in self.crossing_list]
        try:
            unique = len(set(labels)) == len(labels)
        except TypeError as error:
            raise TypeError("Crossing labels must be hashable.") from error
        if not unique:
            raise ValueError("Crossing labels must be unique.")

        outgoing = self._outgoing_ports(orientation)
        code = {}
        for node_index, crossing in enumerate(self.node_list):
            first_port = next(
                (
                    port
                    for port in range(4)
                    if (node_index, port) in outgoing
                    and (node_index, (port + 1) % 4) in outgoing
                ),
                None,
            )
            if first_port is None:
                raise RuntimeError(
                    f"Could not place the outgoing strands of crossing "
                    f"{crossing.label!r} in the NE and NW positions."
                )
            ports = tuple((first_port + offset) % 4 for offset in range(4))
            over_ports = (0, 2) if crossing.crossing else (1, 3)
            code[crossing.label] = {
                "strands": [crossing.incident_edges[port].label for port in ports],
                "sign": first_port in over_ports,
            }
        self.planar_code = code
        return code

    def crossing_swap(self, crossing_label):
        """Return a copy with one crossing and its oriented sign switched."""
        self._planar_entry(crossing_label, "swapping")
        node_index, target = next(
            (index, item)
            for index, item in enumerate(self.node_list)
            if item.label == crossing_label
        )
        replacement = node(
            target.label,
            target.incident_edges,
            "crossing",
            not target.crossing,
        )
        swapped = self.copy()
        nodes = list(swapped.node_list)
        nodes[node_index] = replacement
        swapped.node_list = tuple(nodes)
        swapped.crossing_list = [
            replacement if item is target else item for item in swapped.crossing_list
        ]
        entry = swapped.planar_code[crossing_label]
        entry["sign"] = not entry["sign"]
        return swapped

    def zero_crossing_resolution(self, crossing_label):
        """Return a copy with one orientation-preserving smoothing."""
        entry = self._planar_entry(crossing_label, "resolving")
        target = next(
            item for item in self.crossing_list if item.label == crossing_label
        )
        strands = self._normalized_edges(target, entry["strands"])
        resolved = self.copy()
        resolved.edge_union(strands[2], strands[1])
        resolved.edge_union(strands[3], strands[0])
        resolved.crossing_list.remove(target)
        resolved.crossing_number -= 1
        del resolved.planar_code[crossing_label]
        return resolved

    def _planar_entry(self, crossing_label, operation):
        if not self.planar_code:
            raise ValueError(
                "Assign a planar code with an explicit orientation before "
                f"{operation} a crossing."
            )
        try:
            return self.planar_code[crossing_label]
        except (KeyError, TypeError) as error:
            raise ValueError(
                f"{crossing_label!r} is not a crossing in self.planar_code."
            ) from error

    @staticmethod
    def _normalized_edges(crossing, strand_labels):
        incident = crossing.incident_edges
        first_port = next(
            port
            for port in range(4)
            if all(
                incident[(port + offset) % 4].label == strand_labels[offset]
                for offset in range(4)
            )
        )
        return tuple(incident[(first_port + offset) % 4] for offset in range(4))

    def writhe(self, orientation):
        """Return the sum of oriented crossing signs."""
        if self.vertex_number:
            raise ValueError("Writhe requires a link with no graph vertices.")
        if not self.crossing_number:
            return 0
        outgoing = self._outgoing_ports(orientation)
        writhe = 0
        for node_index, crossing in enumerate(self.node_list):
            over_pair, under_pair = (
                ((0, 2), (1, 3)) if crossing.crossing else ((1, 3), (0, 2))
            )
            over = next(port for port in over_pair if (node_index, port) in outgoing)
            under = next(port for port in under_pair if (node_index, port) in outgoing)
            over_x, over_y = self.PORT_VECTOR[over]
            under_x, under_y = self.PORT_VECTOR[under]
            determinant = over_x * under_y - over_y * under_x
            writhe += 1 if determinant > 0 else -1
        return writhe
