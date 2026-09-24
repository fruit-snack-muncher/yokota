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

assert (graph.yokota() - (DELTA**3 - DELTA)).expand() == 0
```

On a link diagram with no graph vertices, `yokota()` is the product of its
bracket polynomial and the result of substituting `A**-1` for `A`.

The union-find state is built from these segment objects. Resolving a crossing
or vertex joins the corresponding pairs of segments, and the resulting
equivalence classes are the components of the resolved diagram.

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
