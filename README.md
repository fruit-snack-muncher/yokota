# yokota

A Python library for resolving diagrams of topological four-regular graphs and
computing Kauffman bracket polynomials.

## Diagram model

An `edge` represents one segment of the diagram between consecutive crossings
or graph vertices. Reuse the same `edge` object at the segment's two endpoints.
A node's four incident segments are ordered `(NE, NW, SW, SE)`. This project
uses the following over/under convention:

- `True`: the `NE-SW` strand passes over the `NW-SE` strand.
- `False`: the `NW-SE` strand passes over the `NE-SW` strand.

These values do not specify oriented crossing signs. Writhe and the Jones
polynomial additionally require an explicit orientation of every link
component.

`TopologicalGraph.from_node_spec()` constructs a closed graph diagram from
indexed segment data. Every entry contains four indices in `(NE, NW, SW, SE)`
order followed by `True` or `False` for a crossing, or `None` for a graph
vertex. Indices start at zero, are contiguous, and must each occur exactly
twice.

For example, a two-crossing Hopf diagram has four segment objects:

```python
from yokota import A, DELTA, TopologicalGraph

hopf = TopologicalGraph.from_node_spec([
    ([3, 1, 0, 2], True),
    ([2, 0, 1, 3], True),
])

bracket = hopf.bracket_polynomial()
assert (bracket - ((A**2 + A**-2) * DELTA + 2)).expand() == 0
assert bracket.subs(DELTA, -A**2 - A**-2).expand() == -A**4 - A**-4
```

For a four-valent graph, `yokota()` combines the bracket polynomials of all
binary vertex resolutions. For example, this one-vertex diagram has two loop
segments:

```python
from yokota import DELTA, TopologicalGraph, edge, node

first, second = edge("first"), edge("second")
graph = TopologicalGraph([
    node("vertex", [first, first, second, second], "vertex"),
])

assert (graph.yokota() + A**6 + 2*A**2 + 2*A**-2 + A**-6).expand() == 0
```

On a link diagram with no graph vertices, `yokota()` is the product of its
bracket polynomial and the result of substituting `A**-1` for `A`.

The union-find state is built from these segment objects. Resolving a crossing
or vertex joins the corresponding pairs of segments, and the resulting
equivalence classes are the components of the resolved diagram.

## Currently computed invariants

- `bracket_polynomial()` returns the expanded Kauffman bracket in `A`, with
  the unknot normalized to `1`. It is diagram-dependent: Reidemeister II and
  III preserve it, but a positive/negative Reidemeister I curl multiplies it
  by `-A**3` / `-A**-3`. This writhe-related dependence prevents the bracket
  alone from being an invariant under all Reidemeister moves.
- `writhe(orientation)` computes the sum of oriented crossing signs. Writhe
  itself is diagram-dependent. Supply one outgoing `(node_index, port_index)`
  seed per component, using port order `(NE, NW, SW, SE)`.
- `jones_polynomial(orientation)` normalizes the bracket by `(-A**3)**(-writhe)`
  and substitutes `A = T**(-1/4)`. It returns an expanded Laurent expression
  in `T`, allowing half-integer exponents for links. Component orientations
  matter for links; reversing a knot's sole orientation does not change it.
- `homflypt()` uses an assigned planar code and the Knot Atlas convention
  `A*P(L+) - A**-1*P(L-) = Z*P(L0)`, with the unknot normalized to `1`.
  Named-knot values are checked against the Rolfsen table. Link values have
  not yet been independently verified because relative component orientation
  can change the polynomial.
- `yokota()` computes the graph invariant from all binary vertex resolutions
  and their mirror brackets, returning expanded Laurent monomials in `A`
  in descending degree order, with `DELTA` evaluated. For vertex-free links it gives the bracket
  times its image under `A -> A**-1`.

For the bracket's Reidemeister behavior and writhe normalization, see
[Kauffman's bracket exposition](https://homepages.math.uic.edu/~kauffman/Tots/Knots)
and the [Hamburg Jones-polynomial notes](https://wwwp2.math.uni-hamburg.de/home/runkel/Material/SS20/L1slides.pdf).

## Current computational cost

Let `c`, `v`, and `e` count crossings, graph vertices, and segments.
Writhe/orientation traversal takes `O(c + e)` time and space. Bracket and
Jones computations enumerate `2**c` smoothing states; graph bookkeeping
costs approximately `O((c + e) * 2**c)` time (with union-find overhead) and
`O((c + e) * (c + 1))` space for graph copies on the recursive stack.
These bounds exclude SymPy expression storage, expansion, and arithmetic.
Yokota performs `2**v` bracket computations and constructs a dense
`2**v` by `2**v` matrix, requiring `O(2**{2v})` matrix entries and scalar
operations for the final contraction. Symbolic expression growth adds to
these costs; the current implementations are intended for small diagrams.

## Visual editor

After installation, launch from the repository with:

```powershell
.\.venv\Scripts\python.exe -m yokota.editor
```

1. Use **Add** to select a crossing or vertex, then click to place it.
   The positive/negative crossing tools select NE-SW-over / NW-SE-over;
   these tool names do not specify oriented crossing signs.
2. Choose **Add > Edge** and click two unused quadrant handles to connect
   them. Edges route automatically using horizontal, vertical, and diagonal
   segments. Connect every handle before computing; **Validate** reports
   missing connections and routing problems. Esc or right-click cancels a
   pending edge.
3. For Jones or HOMFLYPT computation on a crossing-only diagram, select **Orient**
   and click one edge on each component. Arrows in the middle of the edges
   show the forced directions along each strand component. Clicking an
   oriented edge reverses its entire component and replaces its seed.
4. Select **Bracket polynomial**, **Jones polynomial**, **HOMFLYPT polynomial**,
   or **Yokota invariant**, then **Compute**. Bracket, Jones, and HOMFLYPT
   require crossings only; Jones and HOMFLYPT also require orientation. Yokota
   supports both links and graphs with vertices and needs no orientation.
   The bottom panel displays typeset output and copyable TeX,
   with negative powers rather than variables in denominators.

Use **Select / move** to drag nodes, the mouse wheel to zoom, and a middle-button
drag to pan. In **Select / move**, double-click a node or edge to change its
number, swapping when the target
label is already used; **Delete** removes the clicked object. The right panel
shows the current `node_spec`, label-to-index mappings, and orientation seeds.
Seeds refer to indices in that displayed specification, not necessarily the
visible node labels. Copy the specification into `TopologicalGraph.from_node_spec()`
and pass the seed list to `writhe()` or `jones_polynomial()` to reproduce an
oriented calculation.

## Development setup

Requires Python 3.12 or later. From this directory in PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
.\.venv\Scripts\python.exe -m pytest
```

Optional activation: `.\.venv\Scripts\Activate.ps1`. The commands above work without activation.

After the editable install, `from yokota import TopologicalGraph` works in
scripts run with this virtual environment. Package code lives in `src/yokota/`,
and tests live in `tests/`.

The `.venv` directory is local and ignored by Git. Recreate it with the setup commands on each machine.

## License

MIT; see LICENSE.
