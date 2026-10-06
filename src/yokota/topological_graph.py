"""Compatibility facade for the diagram model and invariant methods."""

from .diagram import Diagram, edge, node
from .invariants import InvariantMixin
from .oriented import OrientedLinkMixin
from .symbols import A, DELTA, HOMFLY_UNLINK, T, Z, YOKOTA_PAIRING


M = YOKOTA_PAIRING


class TopologicalGraph(InvariantMixin, OrientedLinkMixin, Diagram):
    """A four-regular diagram with resolution and invariant operations."""


__all__ = [
    "A",
    "DELTA",
    "HOMFLY_UNLINK",
    "T",
    "Z",
    "TopologicalGraph",
    "edge",
    "node",
]
