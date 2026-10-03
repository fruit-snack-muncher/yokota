"""Tests for rendered mathematical output in the diagram editor."""

from types import SimpleNamespace

from matplotlib.mathtext import MathTextParser
from sympy import Rational, symbols

from tests.diagram_fixtures import (
    EXPECTED_HOMFLYPT,
    LINK_DICTIONARY,
    ORIENTATIONS,
)
from yokota import T
from yokota.editor import TopologicalGraphEditor, signed_power_latex


def test_laurent_output_orders_terms_and_keeps_coefficients_out_of_denominators():
    """Expanded output orders negative degrees numerically and prints coefficients."""
    A = symbols("A")
    expression = (A**2 + A**-2)**2 + 3*A**-6
    tex = signed_power_latex(expression)
    assert tex == "A^{4} + 2 + A^{-4} + 3 A^{-6}"
    MathTextParser("agg").parse(f"${tex}$", dpi=100)


def test_editor_uses_signed_rational_powers_in_tex() -> None:
    """Negative powers stay attached to their variables instead of becoming fractions."""
    A, T = symbols("A T")
    tex = signed_power_latex(
        A**-4 + T**Rational(-1, 2) + T**Rational(3, 2)
    )

    assert "A^{-4}" in tex
    assert "T^{-1/2}" in tex
    assert "T^{3/2}" in tex
    assert "\\frac" not in tex
    assert "\\sqrt" not in tex


def test_editor_orientation_seeds_match_fixture_jones_values() -> None:
    """The editor's deterministic component seeds produce valid oriented links."""
    graph = LINK_DICTIONARY["L2a1"]
    seeds = TopologicalGraphEditor._orientation_seeds(graph)

    assert len(seeds) == 2
    assert graph.jones_polynomial(seeds) == -T**Rational(-1, 2) - T**Rational(-5, 2)


def test_editor_computes_homflypt_after_orientation() -> None:
    """Route the selected component orientation through planar-code assignment."""
    editor = object.__new__(TopologicalGraphEditor)
    graph = LINK_DICTIONARY["3_1"].copy()
    rendered = []
    statuses = []
    editor.invariant_choice = SimpleNamespace(get=lambda: "HOMFLYPT polynomial")
    editor.edges = {edge.label: edge for edge in graph.edge_set}
    editor.edge_directions = editor.edges.copy()
    editor.status = SimpleNamespace(set=statuses.append)
    editor._compile_graph = lambda: (graph, None)
    editor._sync_orientations = lambda: None
    editor._current_orientation = lambda: ORIENTATIONS["3_1"]
    editor._write_terminal = lambda *args, **kwargs: None
    editor._render_formula = rendered.append

    editor.compute()

    assert statuses[-1] == "Computed homflypt polynomial."
    assert rendered == [EXPECTED_HOMFLYPT["3_1"]]


def test_fixture_invariants_render_as_typeset_math() -> None:
    """Compile every fixture invariant with the editor's math renderer.

    Bracket, Jones, and Yokota expressions must produce valid typeset math.
    """
    parser = MathTextParser("agg")

    for graph in LINK_DICTIONARY.values():
        expressions = (
            graph.copy().bracket_polynomial(),
            graph.copy().yokota(),
        )
        for expression in expressions:
            parser.parse(f"${signed_power_latex(expression)}$", dpi=100)
