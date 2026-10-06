"""Kauffman bracket, Jones, HOMFLYPT, and Yokota computations."""

from itertools import product

from sympy import Add, Matrix, Rational, expand, kronecker_product

from .symbols import A, DELTA, HOMFLY_UNLINK, T, Z, YOKOTA_PAIRING


class InvariantMixin:
    def bracket_polynomial(self):
        if self.vertex_number:
            raise ValueError(
                "The bracket polynomial only accepts TopologicalGraphs with 0 "
                f"vertices; got {self.vertex_number}."
            )
        return expand(self._bracket_polynomial())

    def _bracket_polynomial(self):
        if not self.crossing_number:
            return (-A**2 - A**-2) ** (self.component_count() - 1)
        first, second = self.crossing_resolution(0)
        return A * first._bracket_polynomial() + A**-1 * second._bracket_polynomial()

    def jones_polynomial(self, orientation):
        normalized = expand(
            (-A**3) ** (-self.writhe(orientation)) * self.bracket_polynomial()
        )
        return expand(normalized.subs(A, T ** Rational(-1, 4)))

    def homflypt(self):
        """Compute HOMFLYPT using descending diagrams and the skein relation."""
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
        bad_crossing, components = self._homflypt_bad_crossing()
        if bad_crossing is None:
            return HOMFLY_UNLINK ** (components - 1)

        positive = self.planar_code[bad_crossing]["sign"]
        switched = self.crossing_swap(bad_crossing)._homflypt()
        smoothed = self.zero_crossing_resolution(bad_crossing)._homflypt()
        if positive:
            return A**-2 * switched + A**-1 * Z * smoothed
        return A**2 * switched - A * Z * smoothed

    def _homflypt_bad_crossing(self):
        """Return the first under-first crossing and the component count."""
        if not self.crossing_number:
            return None, self.component_count()

        order_by_label = {
            crossing.label: index
            for index, crossing in enumerate(self.crossing_list)
        }
        ports_by_root = {}
        for crossing in self.crossing_list:
            label = crossing.label
            strands = self._normalized_edges(
                crossing, self.planar_code[label]["strands"]
            )
            order = order_by_label[label]
            for port, segment in enumerate(strands):
                root = self.edge_find(segment)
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
        unseen = {
            (order, port) for order in range(len(labels)) for port in (0, 1)
        }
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
                current = incoming_order, outgoing_port

        closed_components = len(
            {self.edge_find(segment) for segment in self.edge_set}
            - set(ports_by_root)
        )
        return None, active_components + closed_components

    def yokota(self):
        """Compute the Yokota invariant from all binary vertex resolutions."""
        middle = Matrix([[1]])
        for _ in range(self.vertex_number):
            middle = kronecker_product(middle, YOKOTA_PAIRING)

        brackets = [
            self.vertex_resolution("".join(bits)).bracket_polynomial()
            for bits in product("01", repeat=self.vertex_number)
        ]
        mirrors = [polynomial.subs(A, A**-1) for polynomial in brackets]
        result = Matrix([brackets]) * middle * Matrix(mirrors)
        polynomial = expand(result[0, 0].subs(DELTA, -A**2 - A**-2))
        terms = sorted(
            Add.make_args(polynomial),
            key=lambda term: term.as_powers_dict().get(A, 0),
            reverse=True,
        )
        return Add(*terms, evaluate=False) if len(terms) > 1 else polynomial
