"""A small interactive editor for constructing :class:`TopologicalGraph` objects.

Run the editor with ``python -m yokota.editor``.  This module intentionally
keeps its editable, possibly incomplete diagram separate from the validated
``TopologicalGraph`` representation used by the rest of the package.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import hypot
import tkinter as tk
from tkinter import ttk, simpledialog, messagebox

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from sympy import Add, expand, latex, sympify

from .topological_graph import TopologicalGraph


QUADRANTS = ("NE", "NW", "SW", "SE")
QUADRANT_VECTORS = {
    "NE": (1, -1),
    "NW": (-1, -1),
    "SW": (-1, 1),
    "SE": (1, 1),
}


def signed_power_latex(expression) -> str:
    """Render expanded monomials in descending degree with signed exponents."""
    expression = expand(sympify(expression))
    variables = sorted(expression.free_symbols, key=str)
    terms = sorted(Add.make_args(expression), key=lambda term: tuple(
        term.as_powers_dict().get(v, 0) for v in variables), reverse=True)
    output = ""
    for term in terms:
        coefficient, factors = term.as_coeff_Mul()
        powers = factors.as_powers_dict()
        body = " ".join(
            latex(v) if powers[v] == 1 else f"{latex(v)}^{{{powers[v]}}}"
            for v in variables if powers.get(v, 0) != 0
        )
        if abs(coefficient) != 1 or not body:
            body = latex(abs(coefficient)) + (" " + body if body else "")
        sign = "-" if coefficient < 0 else "+"
        output += (("-" if coefficient < 0 else "") if not output
                   else f" {sign} ") + body
    return output


@dataclass
class EditorNode:
    """A positioned node that may be incomplete while it is being edited."""

    identifier: int
    x: float
    y: float
    crossing: bool | None
    ports: dict[str, int | None] = field(
        default_factory=lambda: {quadrant: None for quadrant in QUADRANTS}
    )


@dataclass
class EditorEdge:
    """An edge joining two named quadrant ports."""

    identifier: int
    first: tuple[int, str]
    second: tuple[int, str]


class TopologicalGraphEditor:
    """Barebones Tk editor for assembling and validating graph diagrams."""

    NODE_RADIUS = 22
    PORT_RADIUS = 5
    PORT_OFFSET = 25
    EDGE_STUB = 15
    EDGE_CLEARANCE = 24
    NODE_CLEARANCE = 55
    MIN_NODE_SPACING = 100
    CORNER_CUT = 18
    SELF_LOOP_MARGIN = 5
    ROUTE_MARGIN = 8
    GRID = 10

    def __init__(self, root: tk.Tk):
        self.root = root
        self.root.title("Yokota diagram editor")
        self.root.geometry("1100x780")

        self.nodes: dict[int, EditorNode] = {}
        self.edges: dict[int, EditorEdge] = {}
        self.orientation_seeds = []
        self.edge_directions = {}
        self.next_node_id = 0
        self.next_edge_id = 0

        self.mode = tk.StringVar(value="select")
        self.status = tk.StringVar(
            value="Choose a node tool, then click the drawing area."
        )
        self.pending_port: tuple[int, str] | None = None
        self.selected_node: int | None = None
        self.drag_offset: tuple[float, float] | None = None
        self.drag_origin: tuple[float, float] | None = None
        self.drag_failure_count = 0
        self.drag_moved = False
        self.current_routes: dict[int, list[tuple[float, float]]] = {}
        self.unrouted_edges: list[int] = []
        self.zoom_scale = 1.0
        self.view_x = 0.0
        self.view_y = 0.0
        self.pan_anchor: tuple[float, float, float, float] | None = None
        self.zoom_text = tk.StringVar(value="100%")
        self.invariant_choice = tk.StringVar(value="Bracket polynomial")

        self._build_interface()
        self._bind_shortcuts()
        self.redraw()

    def _build_interface(self) -> None:
        toolbar = ttk.Frame(self.root, padding=6)
        toolbar.pack(fill=tk.X)

        help_button = ttk.Button(toolbar, text="Help", command=self._show_help)
        help_button.pack(side=tk.RIGHT, padx=2)

        tools = (("Select / move", "select"), ("Delete", "delete"),
                 ("Orient", "orient"))
        for label, value in tools:
            ttk.Radiobutton(
                toolbar,
                text=label,
                value=value,
                variable=self.mode,
                command=self._mode_changed,
            ).pack(side=tk.LEFT, padx=2)

        add_button = ttk.Menubutton(toolbar, text="Add")
        self.add_menu = tk.Menu(add_button, tearoff=False)
        for label, value in (
            ("Positive crossing", "positive"),
            ("Negative crossing", "negative"),
            ("Vertex", "vertex"),
            ("Edge", "edge"),
        ):
            self.add_menu.add_radiobutton(
                label=label,
                value=value,
                variable=self.mode,
                command=self._mode_changed,
            )
        add_button["menu"] = self.add_menu
        add_button.pack(side=tk.LEFT, padx=2)

        ttk.Separator(toolbar, orient=tk.VERTICAL).pack(
            side=tk.LEFT, fill=tk.Y, padx=8
        )
        ttk.Button(toolbar, text="Validate", command=self.validate).pack(
            side=tk.LEFT, padx=2
        )
        self.invariant_menu = ttk.Combobox(
            toolbar,
            textvariable=self.invariant_choice,
            values=(
                "Bracket polynomial",
                "Jones polynomial",
                "HOMFLYPT polynomial",
                "Yokota invariant",
            ),
            state="readonly",
            width=19,
        )
        self.invariant_menu.pack(side=tk.LEFT, padx=2)
        ttk.Button(toolbar, text="Compute", command=self.compute).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Button(toolbar, text="Clear", command=self.clear).pack(
            side=tk.LEFT, padx=2
        )
        ttk.Separator(toolbar, orient=tk.VERTICAL).pack(
            side=tk.LEFT, fill=tk.Y, padx=8
        )
        ttk.Button(toolbar, text="−", width=3, command=self.zoom_out).pack(
            side=tk.LEFT, padx=1
        )
        ttk.Button(toolbar, text="100%", command=self.reset_zoom).pack(
            side=tk.LEFT, padx=1
        )
        ttk.Button(toolbar, text="+", width=3, command=self.zoom_in).pack(
            side=tk.LEFT, padx=1
        )
        ttk.Label(toolbar, textvariable=self.zoom_text, width=6).pack(
            side=tk.LEFT, padx=(4, 0)
        )

        body = tk.PanedWindow(
            self.root, orient=tk.HORIZONTAL, sashwidth=6,
            borderwidth=0, opaqueresize=True,
        )
        body.pack(fill=tk.BOTH, expand=True)

        canvas_frame = ttk.Frame(body)
        preview_frame = ttk.Frame(body, padding=(8, 4))
        body.add(canvas_frame, stretch="always", minsize=0)
        body.add(preview_frame, stretch="never", minsize=1)
        self.body = body
        self.preview_frame = preview_frame
        self.root.bind("<Configure>", self._resize_preview_minimum, add="+")

        self.canvas = tk.Canvas(
            canvas_frame,
            background="white",
            highlightthickness=0,
        )
        canvas_frame.rowconfigure(0, weight=1)
        canvas_frame.columnconfigure(0, weight=1)
        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<Double-Button-1>", self._on_double_click)
        self.canvas.bind("<B1-Motion>", self._on_drag)
        self.canvas.bind("<ButtonRelease-1>", self._on_release)
        self.canvas.bind("<Button-3>", lambda _event: self._cancel_edge())
        self.canvas.bind("<MouseWheel>", self._on_mousewheel)
        self.canvas.bind("<Button-4>", lambda event: self._zoom_at(1.15, event.x, event.y))
        self.canvas.bind("<Button-5>", lambda event: self._zoom_at(1 / 1.15, event.x, event.y))
        self.canvas.bind("<ButtonPress-2>", self._begin_pan)
        self.canvas.bind("<B2-Motion>", self._pan)
        self.canvas.bind("<ButtonRelease-2>", self._end_pan)
        self.canvas.bind("<Configure>", lambda _event: self.redraw())

        terminal_frame = ttk.Frame(canvas_frame, padding=(6, 5))
        terminal_frame.grid(row=1, column=0, sticky="ew")
        ttk.Label(terminal_frame, text="Invariant output").pack(anchor=tk.W)
        self.formula_figure = Figure(
            figsize=(7, 1.0),
            dpi=100,
            facecolor="#171717",
        )
        self.formula_axis = self.formula_figure.add_axes((0, 0, 1, 1))
        self.formula_axis.set_axis_off()
        self.formula_artist = self.formula_axis.text(
            0.02,
            0.5,
            "Compute an invariant to render it here.",
            color="#d8e4d8",
            fontsize=11,
            horizontalalignment="left",
            verticalalignment="center",
        )
        self.formula_canvas = FigureCanvasTkAgg(
            self.formula_figure,
            master=terminal_frame,
        )
        self.formula_canvas.get_tk_widget().pack(fill=tk.X, pady=(3, 4))

        ttk.Label(terminal_frame, text="TeX source").pack(anchor=tk.W)
        self.terminal = tk.Text(
            terminal_frame,
            height=4,
            wrap=tk.WORD,
            background="#171717",
            foreground="#d8e4d8",
            insertbackground="#d8e4d8",
            font=("TkFixedFont", 10),
            relief=tk.FLAT,
            padx=8,
            pady=6,
            state=tk.DISABLED,
        )
        self.terminal.pack(fill=tk.X, pady=(3, 0))
        self._write_terminal(
            "> Compute an invariant to display its TeX representation.\n"
        )

        ttk.Label(preview_frame, text="Generated node_spec").pack(anchor=tk.W)
        self.preview = tk.Text(
            preview_frame,
            width=35,
            wrap=tk.WORD,
            font=("TkFixedFont", 10),
            state=tk.DISABLED,
        )
        self.preview.pack(fill=tk.BOTH, expand=True, pady=(4, 0))

        status_bar = ttk.Label(
            self.root,
            textvariable=self.status,
            anchor=tk.W,
            padding=(8, 5),
            relief=tk.SUNKEN,
        )
        status_bar.pack(fill=tk.X)

    def _resize_preview_minimum(self, event) -> None:
        """Keep the preview visible without reserving more than one sixth."""
        if event.widget is self.root:
            minimum = max(1, min(160, event.width // 6))
            self.body.paneconfigure(self.preview_frame, minsize=minimum)

    def _show_help(self) -> None:
        """Show a compact introduction to drawing and computing invariants."""
        messagebox.showinfo(
            "Getting started",
            "1. Add crossings or vertices, then click to place them.\n"
            "2. Add > Edge: click two free quadrant handles.\n"
            "3. Connect every handle and click Validate.\n"
            "4. Choose Bracket, Jones, HOMFLYPT or Yokota, then click Compute.\n\n"
            "Jones/HOMFLYPT: use Orient on each component.\n"
            "Orient: click an oriented edge again to reverse its component.\n"
            "Yokota works for links and graphs with vertices, without orientation.\n\n"
            "Select / move: drag nodes.\n"
            "Mouse wheel: zoom.\n"
            "Middle-button drag: pan.\n"
            "Select / move: double-click a node or edge to relabel.\n"
            "Relabelling to a used label swaps the two labels.\n"
            "Delete: click a node or edge.\n"
            "Esc or right-click: cancel a pending edge.",
            parent=self.root,
        )

    def _bind_shortcuts(self) -> None:
        shortcuts = {
            "s": "select",
            "p": "positive",
            "n": "negative",
            "v": "vertex",
            "e": "edge",
            "d": "delete",
        }
        for key, mode in shortcuts.items():
            self.root.bind(
                key,
                lambda _event, selected_mode=mode: self._set_mode(selected_mode),
            )
        self.root.bind("<Escape>", lambda _event: self._cancel_edge())
        self.root.bind("<Delete>", lambda _event: self._delete_selected_node())

    def _set_mode(self, mode: str) -> None:
        self.mode.set(mode)
        self._mode_changed()

    def zoom_in(self) -> None:
        """Zoom in around the center of the editing canvas."""
        self._zoom_at(1.25)

    def zoom_out(self) -> None:
        """Zoom out around the center of the editing canvas."""
        self._zoom_at(0.8)

    def reset_zoom(self) -> None:
        """Return to 100% while preserving the world point at view center."""
        self._zoom_at(1 / self.zoom_scale)

    def _on_mousewheel(self, event: tk.Event) -> str:
        factor = 1.15 if event.delta > 0 else 1 / 1.15
        self._zoom_at(factor, event.x, event.y)
        return "break"

    def _zoom_at(
        self,
        factor: float,
        screen_x: float | None = None,
        screen_y: float | None = None,
    ) -> None:
        width = max(self.canvas.winfo_width(), 1)
        height = max(self.canvas.winfo_height(), 1)
        if screen_x is None:
            screen_x = width / 2
        if screen_y is None:
            screen_y = height / 2
        world_x, world_y = self._screen_to_world(screen_x, screen_y)
        new_scale = max(0.25, min(3.0, self.zoom_scale * factor))
        if new_scale == self.zoom_scale:
            return
        self.zoom_scale = new_scale
        self.view_x = world_x - screen_x / new_scale
        self.view_y = world_y - screen_y / new_scale
        self.zoom_text.set(f"{round(new_scale * 100)}%")
        self.status.set(
            f"Zoom {round(new_scale * 100)}%. Middle-drag to pan."
        )
        self.redraw((self.current_routes, self.unrouted_edges))

    def _begin_pan(self, event: tk.Event) -> None:
        self.pan_anchor = (event.x, event.y, self.view_x, self.view_y)
        self.canvas.configure(cursor="fleur")

    def _pan(self, event: tk.Event) -> None:
        if self.pan_anchor is None:
            return
        start_x, start_y, origin_x, origin_y = self.pan_anchor
        self.view_x = origin_x - (event.x - start_x) / self.zoom_scale
        self.view_y = origin_y - (event.y - start_y) / self.zoom_scale
        self.redraw((self.current_routes, self.unrouted_edges))

    def _end_pan(self, _event: tk.Event) -> None:
        self.pan_anchor = None
        self.canvas.configure(cursor="")

    def _screen_to_world(
        self, screen_x: float, screen_y: float
    ) -> tuple[float, float]:
        scale = getattr(self, "zoom_scale", 1.0)
        return (
            screen_x / scale + getattr(self, "view_x", 0.0),
            screen_y / scale + getattr(self, "view_y", 0.0),
        )

    def _world_to_screen(
        self, point: tuple[float, float]
    ) -> tuple[float, float]:
        scale = getattr(self, "zoom_scale", 1.0)
        return (
            (point[0] - getattr(self, "view_x", 0.0)) * scale,
            (point[1] - getattr(self, "view_y", 0.0)) * scale,
        )

    def _visible_world_bounds(self) -> tuple[float, float, float, float]:
        scale = getattr(self, "zoom_scale", 1.0)
        left = getattr(self, "view_x", 0.0)
        top = getattr(self, "view_y", 0.0)
        width = max(self.canvas.winfo_width(), 700) / scale
        height = max(self.canvas.winfo_height(), 500) / scale
        return left, left + width, top, top + height

    def _mode_changed(self) -> None:
        self._cancel_edge(redraw=False)
        descriptions = {
            "select": "Drag a node to move it.",
            "positive": "Click to add a crossing with NE-SW over.",
            "negative": "Click to add a crossing with NW-SE over.",
            "vertex": "Click to add a four-valent graph vertex.",
            "edge": "Click two unused quadrant handles to connect them.",
            "delete": "Click a node or edge to delete it.",
            "orient": "Click an edge to orient its component; click again to reverse it.",
        }
        self.status.set(descriptions[self.mode.get()])
        self.redraw()

    def _on_click(self, event: tk.Event) -> None:
        world_x, world_y = self._screen_to_world(event.x, event.y)
        mode = self.mode.get()
        if mode in {"positive", "negative", "vertex"}:
            crossing = {"positive": True, "negative": False, "vertex": None}[mode]
            self._add_node(world_x, world_y, crossing)
        elif mode == "edge":
            self._choose_edge_port(world_x, world_y)
        elif mode == "delete":
            self._delete_at(world_x, world_y, event.x, event.y)
        elif mode == "orient":
            if any(n.crossing is None for n in self.nodes.values()):
                self.status.set("Orientation requires crossings only.")
                return
            for item in reversed(self.canvas.find_overlapping(
                event.x - 6, event.y - 6, event.x + 6, event.y + 6
            )):
                for tag in self.canvas.gettags(item):
                    if tag.startswith("edge:"):
                        self._orient_component(int(tag.split(":")[1]))
                        self.redraw((self.current_routes, self.unrouted_edges))
                        return
        else:
            self._begin_selection(world_x, world_y)

    def _on_double_click(self, event: tk.Event):
        """Relabel in selection mode, without triggering another tool's action."""
        if self.mode.get() != "select":
            return "break"
        self.drag_offset = self.drag_origin = None
        self.drag_moved = False
        world_x, world_y = self._screen_to_world(event.x, event.y)
        node_id = self._node_at(world_x, world_y)
        if node_id is not None:
            self._prompt_relabel("node", node_id)
            return "break"
        for item in reversed(self.canvas.find_overlapping(
            event.x - 6, event.y - 6, event.x + 6, event.y + 6
        )):
            for tag in self.canvas.gettags(item):
                if tag.startswith("edge:"):
                    self._prompt_relabel("edge", int(tag.split(":")[1]))
                    return "break"
        return "break"

    def _on_drag(self, event: tk.Event) -> None:
        if self.mode.get() != "select" or self.selected_node is None:
            return
        if self.drag_offset is None:
            return
        node = self.nodes[self.selected_node]
        offset_x, offset_y = self.drag_offset
        world_x, world_y = self._screen_to_world(event.x, event.y)
        proposed_x, proposed_y = self._bounded_node_position(
            world_x - offset_x, world_y - offset_y
        )
        if not self._node_position_is_clear(
            self.selected_node, proposed_x, proposed_y
        ):
            self.status.set("Move rejected: nodes need more separation.")
            return

        node.x, node.y = proposed_x, proposed_y
        self.drag_moved = True
        self.status.set("Release to check this placement; edges are hidden.")
        self._redraw_drag_preview()

    def _on_release(self, _event: tk.Event) -> None:
        if (
            self.mode.get() == "select"
            and self.selected_node is not None
            and self.drag_origin is not None
            and self.drag_moved
        ):
            route_result = self._routes_after_node_move(self.selected_node)
            if (
                route_result is None
                or len(route_result[1]) > self.drag_failure_count
            ):
                node = self.nodes[self.selected_node]
                node.x, node.y = self.drag_origin
                self.status.set(
                    "Move rejected: it would make one or more edges unroutable."
                )
                self.redraw((self.current_routes, self.unrouted_edges))
            else:
                routes, new_failures = route_result
                self.status.set(f"Moved node {self.selected_node}.")
                self.redraw((routes, new_failures))
        self.drag_offset = None
        self.drag_origin = None
        self.drag_moved = False

    def _add_node(self, x: float, y: float, crossing: bool | None) -> None:
        x, y = self._bounded_node_position(x, y)
        if not self._node_position_is_clear(None, x, y):
            self.status.set("Node not added: choose a less crowded position.")
            return
        if not self._point_is_clear_of_routes((x, y)):
            self.status.set("Node not added: it would overlap an existing edge.")
            return
        node_id = self.next_node_id
        self.next_node_id += 1
        self.nodes[node_id] = EditorNode(
            node_id,
            x,
            y,
            crossing,
        )
        kind = "vertex" if crossing is None else "crossing"
        self.status.set(f"Added {kind} {node_id}.")
        self.redraw((self.current_routes, self.unrouted_edges))

    def _choose_edge_port(self, x: float, y: float) -> None:
        endpoint = self._port_at(x, y)
        if endpoint is None:
            self.status.set("Click directly on a quadrant handle.")
            return

        node_id, quadrant = endpoint
        if self.nodes[node_id].ports[quadrant] is not None:
            self.status.set(f"{node_id}:{quadrant} is already connected.")
            return

        if self.pending_port is None:
            self.pending_port = endpoint
            self.status.set(
                f"Starting at {node_id}:{quadrant}; choose a second handle."
            )
            self.redraw()
            return

        if endpoint == self.pending_port:
            self.status.set("Choose a different handle, or press Escape to cancel.")
            return

        edge_id = self.next_edge_id
        self.next_edge_id += 1
        first = self.pending_port
        self.edges[edge_id] = EditorEdge(edge_id, first, endpoint)
        self.nodes[first[0]].ports[first[1]] = edge_id
        self.nodes[node_id].ports[quadrant] = edge_id
        self.pending_port = None
        old_routes = self.current_routes.copy()
        routes, failures = self._reroute_for_new_edge(edge_id)
        changed_routes = sum(
            edge_key in old_routes and old_routes[edge_key] != route
            for edge_key, route in routes.items()
        )
        if edge_id in failures:
            self.status.set(f"Added edge {edge_id}, but no route was found.")
        elif changed_routes:
            self.status.set(
                f"Added edge {edge_id}; rerouted {changed_routes} existing "
                "edge(s)."
            )
        else:
            self.status.set(f"Added edge {edge_id}.")
        self.redraw((routes, sorted(failures)))

    def _begin_selection(self, x: float, y: float) -> None:
        node_id = self._node_at(x, y)
        self.selected_node = node_id
        if node_id is None:
            self.status.set("Nothing selected.")
            self.drag_offset = None
        else:
            node = self.nodes[node_id]
            self.drag_offset = (x - node.x, y - node.y)
            self.drag_origin = (node.x, node.y)
            self.drag_failure_count = len(self.unrouted_edges)
            self.drag_moved = False
            self.status.set(f"Selected node {node_id}.")
        self.redraw()

    def _delete_at(
        self,
        x: float,
        y: float,
        screen_x: float,
        screen_y: float,
    ) -> None:
        node_id = self._node_at(x, y)
        if node_id is not None:
            self._delete_node(node_id)
            return

        overlapping = self.canvas.find_overlapping(
            screen_x - 5,
            screen_y - 5,
            screen_x + 5,
            screen_y + 5,
        )
        for item in reversed(overlapping):
            for tag in self.canvas.gettags(item):
                if tag.startswith("edge:"):
                    self._delete_edge(int(tag.split(":", 1)[1]))
                    return
        self.status.set("No node or edge found there.")

    def _delete_selected_node(self) -> None:
        if self.selected_node is not None:
            self._delete_node(self.selected_node)

    def _delete_node(self, node_id: int) -> None:
        edge_ids = {
            edge_id
            for edge_id in self.nodes[node_id].ports.values()
            if edge_id is not None
        }
        for edge_id in edge_ids:
            self._remove_edge(edge_id)
        del self.nodes[node_id]
        self.selected_node = None
        if self.pending_port is not None and self.pending_port[0] == node_id:
            self.pending_port = None
        self.status.set(f"Deleted node {node_id} and its incident edges.")
        self._redraw_with_surviving_routes()

    def _delete_edge(self, edge_id: int) -> None:
        self._remove_edge(edge_id)
        self.status.set(f"Deleted edge {edge_id}.")
        self._redraw_with_surviving_routes()

    def _remove_edge(self, edge_id: int) -> None:
        edge = self.edges.pop(edge_id)
        for node_id, quadrant in (edge.first, edge.second):
            if self.nodes[node_id].ports[quadrant] == edge_id:
                self.nodes[node_id].ports[quadrant] = None

    def _redraw_with_surviving_routes(self) -> None:
        routes = {
            edge_id: route
            for edge_id, route in self.current_routes.items()
            if edge_id in self.edges
        }
        failures = [
            edge_id
            for edge_id in self.unrouted_edges
            if edge_id in self.edges
        ]
        self.redraw((routes, failures))

    def _cancel_edge(self, redraw: bool = True) -> None:
        if self.pending_port is not None:
            self.pending_port = None
            self.status.set("Edge creation cancelled.")
        if redraw:
            self.redraw()

    def clear(self) -> None:
        self.nodes.clear()
        self.edges.clear()
        self.orientation_seeds = []
        self.edge_directions = {}
        self.next_node_id = 0
        self.next_edge_id = 0
        self.pending_port = None
        self.selected_node = None
        self.status.set("Diagram cleared.")
        self._write_terminal(
            "> Compute an invariant to display its TeX representation.\n",
            replace=True,
        )
        self._render_formula(None)
        self.redraw()

    def validate(self) -> None:
        try:
            graph, _node_spec = self._compile_graph()
        except (TypeError, ValueError) as error:
            self.status.set(f"Invalid diagram: {error}")
            return
        message = (
            f"Valid: {len(graph.node_list)} nodes and "
            f"{len(graph.edge_set)} edges."
        )
        if self.unrouted_edges:
            message += f" No collision-free route for {self.unrouted_edges}."
        self.status.set(message)

    def compute(self) -> None:
        try:
            graph, _node_spec = self._compile_graph()
            invariant = self.invariant_choice.get()
            if invariant in ("Jones polynomial", "HOMFLYPT polynomial"):
                if graph.vertex_number:
                    raise ValueError(
                        f"{invariant} requires a knot or link diagram "
                        "without graph vertices"
                    )
                self._sync_orientations()
                if len(self.edge_directions) != len(self.edges):
                    raise ValueError("use Orient to orient every link component")
                orientation = self._current_orientation()
                if invariant == "Jones polynomial":
                    result = graph.jones_polynomial(orientation)
                else:
                    graph.assign_planar_code(orientation)
                    result = graph.homflypt()
                name = invariant
            elif invariant == "Yokota invariant":
                result = graph.yokota()
                name = "Yokota invariant"
            else:
                if graph.vertex_number:
                    raise ValueError("choose Yokota invariant for graphs with vertices")
                result = graph.bracket_polynomial()
                name = "Bracket polynomial"
        except (TypeError, ValueError) as error:
            self.status.set(f"Cannot compute: {error}")
            return
        self.status.set(f"Computed {name.lower()}.")
        self._write_terminal(
            f"> {name}\n"
            f"\\[{signed_power_latex(result)}\\]\n\n"
        )
        self._render_formula(result)

    def _write_terminal(self, text: str, replace: bool = False) -> None:
        """Append text to the read-only invariant output pane."""
        self.terminal.configure(state=tk.NORMAL)
        if replace:
            self.terminal.delete("1.0", tk.END)
        self.terminal.insert(tk.END, text)
        self.terminal.see(tk.END)
        self.terminal.configure(state=tk.DISABLED)

    def _render_formula(self, expression) -> None:
        """Typeset a SymPy expression in the invariant output pane."""
        if expression is None:
            rendered_text = "Compute an invariant to render it here."
            font_size = 11
        else:
            tex = signed_power_latex(expression)
            rendered_text = f"${tex}$"
            font_size = max(8, min(16, 900 / max(len(tex), 1)))
        self.formula_artist.set_text(rendered_text)
        self.formula_artist.set_fontsize(font_size)
        self.formula_canvas.draw_idle()

    def _compile_graph(self) -> tuple[TopologicalGraph, list]:
        if not self.nodes:
            raise ValueError("add at least one node")

        missing = [
            f"{node.identifier}:{quadrant}"
            for node in self.nodes.values()
            for quadrant in QUADRANTS
            if node.ports[quadrant] is None
        ]
        if missing:
            raise ValueError("unconnected ports: " + ", ".join(missing))

        edge_indices = {
            edge_id: index for index, edge_id in enumerate(sorted(self.edges))
        }
        node_spec = []
        for node_id in sorted(self.nodes):
            node = self.nodes[node_id]
            incident = [edge_indices[node.ports[q]] for q in QUADRANTS]
            node_spec.append((incident, node.crossing))
        return TopologicalGraph.from_node_spec(node_spec), node_spec

    @staticmethod
    def _orientation_seeds(graph: TopologicalGraph) -> list[tuple[int, int]]:
        """Choose deterministic outgoing seeds, one for each link component."""
        if graph.crossing_number == 0:
            return []

        endpoints = {}
        for node_index, diagram_node in enumerate(graph.node_list):
            for port_index, incident_edge in enumerate(diagram_node.incident_edges):
                endpoints.setdefault(incident_edge, []).append(
                    (node_index, port_index)
                )
        mates = {}
        for first, second in endpoints.values():
            mates[first], mates[second] = second, first

        seeds = []
        unseen = set(mates)
        while unseen:
            seed = min(unseen)
            seeds.append(seed)
            outgoing = seed
            component = set()
            while outgoing not in component:
                incoming = mates[outgoing]
                component.update((outgoing, incoming))
                outgoing = (
                    incoming[0],
                    TopologicalGraph.OPPOSITE_PORT[incoming[1]],
                )
            unseen.difference_update(component)
        return seeds

    def redraw(
        self,
        route_result: tuple[
            dict[int, list[tuple[float, float]]], list[int]
        ]
        | None = None,
    ) -> None:
        self._sync_orientations()
        self.canvas.delete("all")
        if route_result is None:
            route_result = self._compute_routes()
        routes, self.unrouted_edges = route_result
        self.current_routes = routes
        for edge_id, points in routes.items():
            self._draw_edge(self.edges[edge_id], points)
        for node in self.nodes.values():
            self._draw_node(node)
        if self.unrouted_edges:
            edge_labels = ", ".join(map(str, self.unrouted_edges))
            self.canvas.create_text(
                12,
                12,
                anchor=tk.NW,
                text=f"No non-touching route for edge(s): {edge_labels}",
                fill="#a02020",
                font=("TkDefaultFont", 10, "bold"),
            )
        self._update_preview()

    def _redraw_drag_preview(self) -> None:
        """Draw movable nodes without edges while a placement is unvalidated."""
        self.canvas.delete("all")
        self.canvas.create_text(
            12,
            12,
            anchor=tk.NW,
            text="Edges hidden until the new placement is validated",
            fill="#7a5a00",
            font=("TkDefaultFont", 10, "bold"),
        )
        for node in self.nodes.values():
            self._draw_node(node)
        self._update_preview()

    def _compute_routes(
        self,
    ) -> tuple[dict[int, list[tuple[float, float]]], list[int]]:
        """Route every edge greedily and return both successes and failures."""
        routes: dict[int, list[tuple[float, float]]] = {}
        reserved_routes: list[list[tuple[float, float]]] = []
        failures = []
        for edge_id in sorted(self.edges):
            points = self._find_edge_route(
                self.edges[edge_id], reserved_routes
            )
            if points is None:
                failures.append(edge_id)
                continue
            routes[edge_id] = points
            reserved_routes.append(points)
        return routes, failures

    def _reroute_for_new_edge(
        self, new_edge_id: int
    ) -> tuple[dict[int, list[tuple[float, float]]], list[int]]:
        """Route a new edge, moving existing paths when that improves the plan."""
        edge_ids = sorted(self.edges)
        old_routes = self.current_routes.copy()
        plans = []

        routes = old_routes.copy()
        failures = [
            edge_id
            for edge_id in self.unrouted_edges
            if edge_id != new_edge_id
        ]
        new_route = self._find_edge_route(
            self.edges[new_edge_id], list(routes.values())
        )
        if new_route is None:
            failures.append(new_edge_id)
        else:
            routes[new_edge_id] = new_route
        plans.append((routes, sorted(failures)))

        preferred_new_route = self._find_edge_route(
            self.edges[new_edge_id], []
        )
        if preferred_new_route is not None:
            displaced = {
                edge_id
                for edge_id, route in old_routes.items()
                if self._routes_collide(preferred_new_route, route)
            }
            displaced.update(self.unrouted_edges)
            retained = {
                edge_id: route
                for edge_id, route in old_routes.items()
                if edge_id not in displaced
            }
            rebuilt = retained.copy()
            rebuilt_failures = []
            reserved = list(rebuilt.values())
            new_route = self._find_edge_route(
                self.edges[new_edge_id], reserved
            )
            if new_route is None:
                rebuilt_failures.append(new_edge_id)
            else:
                rebuilt[new_edge_id] = new_route
                reserved.append(new_route)
            for edge_id in sorted(displaced):
                route = self._find_edge_route(self.edges[edge_id], reserved)
                if route is None:
                    rebuilt_failures.append(edge_id)
                    continue
                rebuilt[edge_id] = route
                reserved.append(route)
            plans.append((rebuilt, sorted(rebuilt_failures)))

        other_edges = [edge_id for edge_id in edge_ids if edge_id != new_edge_id]
        route_orders = [
            [new_edge_id, *other_edges],
            [*reversed(other_edges), new_edge_id],
            sorted(
                edge_ids,
                key=lambda edge_id: (
                    self.edges[edge_id].first[0]
                    != self.edges[edge_id].second[0],
                    edge_id != new_edge_id,
                    edge_id,
                ),
            ),
            sorted(
                edge_ids,
                key=lambda edge_id: self._edge_endpoint_distance(edge_id),
            ),
        ]
        seen_orders = set()
        for order in route_orders:
            order_key = tuple(order)
            if order_key in seen_orders:
                continue
            seen_orders.add(order_key)
            plans.append(self._route_edges_in_order(order))

        return min(
            plans,
            key=lambda plan: self._route_plan_score(
                plan, new_edge_id, old_routes
            ),
        )

    def _route_edges_in_order(
        self, edge_ids: list[int]
    ) -> tuple[dict[int, list[tuple[float, float]]], list[int]]:
        """Build a complete route plan in one specified edge order."""
        routes = {}
        failures = []
        reserved = []
        for edge_id in edge_ids:
            route = self._find_edge_route(self.edges[edge_id], reserved)
            if route is None:
                failures.append(edge_id)
                continue
            routes[edge_id] = route
            reserved.append(route)
        return routes, sorted(failures)

    def _route_plan_score(
        self,
        plan: tuple[dict[int, list[tuple[float, float]]], list[int]],
        new_edge_id: int,
        old_routes: dict[int, list[tuple[float, float]]],
    ) -> tuple:
        """Prefer complete, simple plans that minimally disturb old paths."""
        routes, failures = plan
        existing_failures = sum(
            edge_id != new_edge_id for edge_id in failures
        )
        total_bends = sum(self._route_score(route)[0] for route in routes.values())
        total_length = sum(self._route_score(route)[1] for route in routes.values())
        changed_routes = sum(
            edge_id in old_routes and old_routes[edge_id] != route
            for edge_id, route in routes.items()
        )
        return (
            len(failures),
            existing_failures,
            changed_routes,
            total_bends,
            total_length,
        )

    def _edge_endpoint_distance(self, edge_id: int) -> float:
        edge = self.edges[edge_id]
        first = self._port_position(*edge.first)
        second = self._port_position(*edge.second)
        return hypot(second[0] - first[0], second[1] - first[1])

    def _routes_collide(
        self,
        first_route: list[tuple[float, float]],
        second_route: list[tuple[float, float]],
    ) -> bool:
        """Return whether two routes violate the configured edge clearance."""
        return any(
            self._segment_distance(first_a, first_b, second_a, second_b)
            < self.EDGE_CLEARANCE
            for first_a, first_b in zip(first_route, first_route[1:])
            for second_a, second_b in zip(second_route, second_route[1:])
        )

    def _routes_after_node_move(
        self, node_id: int
    ) -> tuple[dict[int, list[tuple[float, float]]], list[int]] | None:
        """Reroute only a moved node's incident edges in linear time."""
        incident_edges = {
            edge_id
            for edge_id in self.nodes[node_id].ports.values()
            if edge_id is not None
        }
        routes = {
            edge_id: route
            for edge_id, route in self.current_routes.items()
            if edge_id not in incident_edges
        }
        if not self._point_is_clear_of_routes(
            (self.nodes[node_id].x, self.nodes[node_id].y), routes.values()
        ):
            return None

        failures = [
            edge_id
            for edge_id in self.unrouted_edges
            if edge_id not in incident_edges
        ]
        reserved_routes = list(routes.values())
        for edge_id in sorted(incident_edges):
            route = self._find_edge_route(
                self.edges[edge_id], reserved_routes
            )
            if route is None:
                failures.append(edge_id)
                continue
            routes[edge_id] = route
            reserved_routes.append(route)
        return routes, sorted(failures)

    def _point_is_clear_of_routes(
        self,
        point: tuple[float, float],
        routes=None,
    ) -> bool:
        """Check one prospective node center against routed edge geometry."""
        if routes is None:
            routes = self.current_routes.values()
        return all(
            self._point_segment_distance(point, first, second)
            >= self.NODE_CLEARANCE
            for route in routes
            for first, second in zip(route, route[1:])
        )

    def _draw_edge(
        self, edge: EditorEdge, points: list[tuple[float, float]]
    ) -> None:
        scale = getattr(self, "zoom_scale", 1.0)
        screen_points = [self._world_to_screen(point) for point in points]
        flattened = [
            coordinate for point in screen_points for coordinate in point
        ]
        self.canvas.create_line(
            *flattened,
            width=max(1, 3 * scale),
            fill="#355f7c",
            joinstyle=tk.ROUND,
            tags=(f"edge:{edge.identifier}", "edge"),
        )
        if edge.identifier in self.edge_directions:
            lengths = [hypot(b[0] - a[0], b[1] - a[1])
                       for a, b in zip(screen_points, screen_points[1:])]
            remaining = sum(lengths) / 2
            for a, b, length in zip(screen_points, screen_points[1:], lengths):
                if length == 0:
                    continue
                if remaining > length:
                    remaining -= length
                    continue
                dx, dy = (b[0] - a[0]) / length, (b[1] - a[1]) / length
                x, y = a[0] + remaining * dx, a[1] + remaining * dy
                if self.edge_directions[edge.identifier] != edge.first:
                    dx, dy = -dx, -dy
                size = max(4, 7 * scale)
                self.canvas.create_polygon(
                    x + size * dx, y + size * dy,
                    x - size * dx - size * dy / 2,
                    y - size * dy + size * dx / 2,
                    x - size * dx + size * dy / 2,
                    y - size * dy - size * dx / 2,
                    fill="#355f7c",
                    tags=(f"edge:{edge.identifier}", "edge"),
                )
                break
        middle = screen_points[len(screen_points) // 2]
        self.canvas.create_text(
            middle[0] + max(4, 7 * scale),
            middle[1] - max(4, 7 * scale),
            text=str(edge.identifier),
            fill="#244459",
            font=("TkDefaultFont", max(6, round(9 * scale)), "bold"),
            tags=(f"edge:{edge.identifier}", "edge"),
        )

    def _draw_node(self, node: EditorNode) -> None:
        scale = getattr(self, "zoom_scale", 1.0)
        x, y = self._world_to_screen((node.x, node.y))
        radius = self.NODE_RADIUS * scale
        selected = node.identifier == self.selected_node
        strand_color = "#111111"
        highlight = "#2d75b5" if selected else strand_color

        if node.crossing is None:
            for quadrant in QUADRANTS:
                px, py = self._world_to_screen(
                    self._port_position(node.identifier, quadrant)
                )
                self.canvas.create_line(
                    x,
                    y,
                    px,
                    py,
                    width=max(1, 3 * scale),
                    fill=strand_color,
                )
            center_radius = max(2, 6 * scale)
            self.canvas.create_oval(
                x - center_radius,
                y - center_radius,
                x + center_radius,
                y + center_radius,
                fill=strand_color,
                outline=strand_color,
            )
            symbol = "v"
        else:
            gap = 6 * scale
            ne = self._world_to_screen(self._port_position(node.identifier, "NE"))
            nw = self._world_to_screen(self._port_position(node.identifier, "NW"))
            sw = self._world_to_screen(self._port_position(node.identifier, "SW"))
            se = self._world_to_screen(self._port_position(node.identifier, "SE"))
            if node.crossing:
                self._draw_gapped_strand(nw, se, x, y, gap, strand_color)
                self.canvas.create_line(
                    *ne,
                    *sw,
                    width=max(1, 4 * scale),
                    fill=strand_color,
                )
                symbol = "+"
            else:
                self._draw_gapped_strand(ne, sw, x, y, gap, strand_color)
                self.canvas.create_line(
                    *nw,
                    *se,
                    width=max(1, 4 * scale),
                    fill=strand_color,
                )
                symbol = "-"

        if selected:
            selection_gap = 7 * scale
            self.canvas.create_oval(
                x - radius - selection_gap,
                y - radius - selection_gap,
                x + radius + selection_gap,
                y + radius + selection_gap,
                outline=highlight,
                width=max(1, 2 * scale),
                dash=(4, 3),
            )

        self.canvas.create_text(
            x,
            y - radius - 16 * scale,
            text=f"{node.identifier}{symbol}",
            fill="#222222",
            font=("TkDefaultFont", max(6, round(9 * scale)), "bold"),
        )

        for quadrant in QUADRANTS:
            px, py = self._world_to_screen(
                self._port_position(node.identifier, quadrant)
            )
            occupied = node.ports[quadrant] is not None
            pending = self.pending_port == (node.identifier, quadrant)
            fill = "#2d75b5" if pending else ("#444444" if occupied else "white")
            outline = "#2d75b5" if pending else "#444444"
            port_radius = max(
                2.5,
                (self.PORT_RADIUS + (2 if pending else 0)) * scale,
            )
            self.canvas.create_oval(
                px - port_radius,
                py - port_radius,
                px + port_radius,
                py + port_radius,
                fill=fill,
                outline=outline,
                width=max(1, 2 * scale),
            )
            label_dx = 10 * scale if "E" in quadrant else -10 * scale
            label_dy = -10 * scale if "N" in quadrant else 10 * scale
            self.canvas.create_text(
                px + label_dx,
                py + label_dy,
                text=quadrant,
                fill="#666666",
                font=("TkDefaultFont", max(5, round(7 * scale))),
            )

    def _draw_gapped_strand(
        self,
        first: tuple[float, float],
        second: tuple[float, float],
        center_x: float,
        center_y: float,
        gap: float,
        color: str,
    ) -> None:
        direction_x = 1 if second[0] > first[0] else -1
        direction_y = 1 if second[1] > first[1] else -1
        self.canvas.create_line(
            *first,
            center_x - direction_x * gap,
            center_y - direction_y * gap,
            width=max(1, 3 * getattr(self, "zoom_scale", 1.0)),
            fill=color,
        )
        self.canvas.create_line(
            center_x + direction_x * gap,
            center_y + direction_y * gap,
            *second,
            width=max(1, 3 * getattr(self, "zoom_scale", 1.0)),
            fill=color,
        )

    def _update_preview(self) -> None:
        edge_indices = {
            edge_id: index for index, edge_id in enumerate(sorted(self.edges))
        }
        lines = [f"# Node labels in row order: {sorted(self.nodes)!r}",
                 f"# Edge label -> spec index: {edge_indices!r}", "["]
        for node_id in sorted(self.nodes):
            node = self.nodes[node_id]
            indices = [
                edge_indices[value] if value is not None else None
                for value in (node.ports[q] for q in QUADRANTS)
            ]
            lines.append(f"    ({indices!r}, {node.crossing!r}),")
        lines.append("]")
        lines.append("\n# Orientation is only available for knots and links (no vertices).")
        lines.append("# Outgoing seeds: (node_spec index, NE/NW/SW/SE index)")
        lines.append(f"orientation = {self._current_orientation()!r}")
        text = "\n".join(lines)
        self.preview.configure(state=tk.NORMAL)
        self.preview.delete("1.0", tk.END)
        self.preview.insert("1.0", text)
        self.preview.configure(state=tk.DISABLED)

    def _prompt_relabel(self, kind, old):
        """Ask for a numeric label and refresh the diagram without rerouting."""
        new = simpledialog.askinteger(
            "Relabel " + kind, f"New label for {kind} {old}:",
            initialvalue=old, minvalue=0, parent=self.root,
        )
        if new is None:
            return
        try:
            self._relabel(kind, old, new)
        except ValueError as error:
            self.status.set(str(error))
            return
        self.redraw((self.current_routes, self.unrouted_edges))
        self.status.set(f"Relabelled {kind} {old} to {new}.")

    def _relabel(self, kind, old, new):
        """Rename or swap identifiers and references, preserving topology and routes."""
        if kind not in ("node", "edge"):
            raise ValueError("Expected node or edge.")
        objects = self.nodes if kind == "node" else self.edges
        if type(new) is not int or new < 0:
            raise ValueError("Labels must be non-negative integers.")
        if old == new:
            return
        labels = {old: new}
        if new in objects:
            labels[new] = old
        renamed_objects = {labels.get(i, i): obj for i, obj in objects.items()}
        for identifier, obj in renamed_objects.items():
            obj.identifier = identifier
        objects.clear()
        objects.update(renamed_objects)
        if kind == "node":
            def renamed(port):
                return (labels.get(port[0], port[0]), port[1]) if port is not None else None
            for edge in self.edges.values():
                edge.first, edge.second = renamed(edge.first), renamed(edge.second)
            self.orientation_seeds = [renamed(p) for p in self.orientation_seeds]
            self.pending_port = renamed(self.pending_port)
            self.selected_node = labels.get(self.selected_node, self.selected_node)
            self.next_node_id = max(self.next_node_id, new + 1)
        else:
            for node in self.nodes.values():
                node.ports = {q: labels.get(e, e) for q, e in node.ports.items()}
            self.current_routes = {labels.get(i, i): route
                                   for i, route in self.current_routes.items()}
            self.unrouted_edges = [labels.get(e, e) for e in self.unrouted_edges]
            self.next_edge_id = max(self.next_edge_id, new + 1)
        self._sync_orientations()

    def _current_orientation(self):
        """Translate current editor seeds into the displayed node_spec indices."""
        indices = {node_id: i for i, node_id in enumerate(sorted(self.nodes))}
        return [(indices[n], QUADRANTS.index(q))
                for n, q in getattr(self, "orientation_seeds", [])]

    def _propagate_orientation(self, seed):
        """Force directions along both sides of a strand, including open strands."""
        pending = [(seed, True)]
        ports, directions = {}, {}
        while pending:
            port, outgoing = pending.pop()
            if port in ports:
                if ports[port] != outgoing:
                    raise ValueError("Inconsistent strand orientation")
                continue
            ports[port] = outgoing
            node_id, quadrant = port
            node = self.nodes[node_id]
            opposite = QUADRANTS[(QUADRANTS.index(quadrant) + 2) % 4]
            pending.append(((node_id, opposite), not outgoing))
            edge_id = node.ports[quadrant]
            if edge_id is None:
                continue
            edge = self.edges[edge_id]
            other = edge.second if edge.first == port else edge.first
            directions[edge_id] = port if outgoing else other
            pending.append((other, not outgoing))
        return directions

    def _sync_orientations(self):
        """Recompute forced directions after edits; newest seed wins on merges."""
        seeds, directions = [], {}
        if not any(n.crossing is None for n in self.nodes.values()):
            for seed in reversed(getattr(self, "orientation_seeds", [])):
                n, q = seed
                if n not in self.nodes or self.nodes[n].ports[q] is None:
                    continue
                component = self._propagate_orientation(seed)
                if directions.keys() & component.keys():
                    continue
                seeds.append(seed)
                directions.update(component)
        self.orientation_seeds = list(reversed(seeds))
        self.edge_directions = directions

    def _orient_component(self, edge_id):
        """Seed an edge or reverse its entire already oriented strand component."""
        self._sync_orientations()
        edge = self.edges[edge_id]
        current = self.edge_directions.get(edge_id)
        seed = edge.second if current == edge.first else edge.first
        self.orientation_seeds.append(seed)
        self._sync_orientations()
        self.status.set("Component orientation updated; arrows and seeds show the current direction.")

    def _node_at(self, x: float, y: float) -> int | None:
        hit_radius = (self.NODE_RADIUS + 8) / getattr(
            self, "zoom_scale", 1.0
        )
        for node_id in reversed(list(self.nodes)):
            node = self.nodes[node_id]
            if (x - node.x) ** 2 + (y - node.y) ** 2 <= hit_radius**2:
                return node_id
        return None

    def _port_at(self, x: float, y: float) -> tuple[int, str] | None:
        hit_radius_squared = (
            (self.PORT_RADIUS + 7) / getattr(self, "zoom_scale", 1.0)
        ) ** 2
        for node_id in reversed(list(self.nodes)):
            for quadrant in QUADRANTS:
                px, py = self._port_position(node_id, quadrant)
                if (x - px) ** 2 + (y - py) ** 2 <= hit_radius_squared:
                    return node_id, quadrant
        return None

    def _port_position(self, node_id: int, quadrant: str) -> tuple[float, float]:
        node = self.nodes[node_id]
        dx, dy = QUADRANT_VECTORS[quadrant]
        return node.x + dx * self.PORT_OFFSET, node.y + dy * self.PORT_OFFSET

    def _octilinear_route(
        self,
        first: tuple[float, float],
        first_quadrant: str,
        second: tuple[float, float],
        second_quadrant: str,
    ) -> list[tuple[float, float]]:
        """Route using only horizontal, vertical, and 45-degree segments."""
        first_vector = QUADRANT_VECTORS[first_quadrant]
        second_vector = QUADRANT_VECTORS[second_quadrant]
        first_stub = (
            first[0] + first_vector[0] * self.EDGE_STUB,
            first[1] + first_vector[1] * self.EDGE_STUB,
        )
        second_stub = (
            second[0] + second_vector[0] * self.EDGE_STUB,
            second[1] + second_vector[1] * self.EDGE_STUB,
        )
        middle = self._octilinear_options(first_stub, second_stub)[0]
        return self._simplify_points([first, *middle, second])

    def _find_edge_route(
        self,
        edge: EditorEdge,
        existing_routes: list[list[tuple[float, float]]],
    ) -> list[tuple[float, float]] | None:
        """Find an octilinear route separated from nodes and earlier edges."""
        first = self._port_position(*edge.first)
        second = self._port_position(*edge.second)
        first_vector = QUADRANT_VECTORS[edge.first[1]]
        second_vector = QUADRANT_VECTORS[edge.second[1]]
        first_stub = (
            first[0] + first_vector[0] * self.EDGE_STUB,
            first[1] + first_vector[1] * self.EDGE_STUB,
        )
        second_stub = (
            second[0] + second_vector[0] * self.EDGE_STUB,
            second[1] + second_vector[1] * self.EDGE_STUB,
        )

        if not self._segment_clear(
            first,
            first_stub,
            existing_routes,
            ignored_nodes={edge.first[0]},
        ):
            return None
        if not self._segment_clear(
            second_stub,
            second,
            existing_routes,
            ignored_nodes={edge.second[0]},
        ):
            return None

        if edge.first[0] == edge.second[0]:
            node = self.nodes[edge.first[0]]
            radius = self.NODE_CLEARANCE + self.SELF_LOOP_MARGIN
            loop_candidates = self._perimeter_route_candidates(
                first_stub,
                second_stub,
                node.x - radius,
                node.x + radius,
                node.y - radius,
                node.y + radius,
            )
            valid_loops = []
            for middle in loop_candidates:
                route = self._chamfer_route(
                    self._simplify_points([first, *middle, second])
                )
                if route is None or not self._turns_are_gentle(route):
                    continue
                if self._edge_route_is_clear(route, edge, existing_routes):
                    valid_loops.append(route)
            if valid_loops:
                return min(valid_loops, key=self._route_score)

        valid_routes = []
        for middle in self._candidate_middle_routes(
            first_stub, second_stub, existing_routes
        ):
            route = self._chamfer_route(
                self._simplify_points([first, *middle, second])
            )
            if route is None or not self._turns_are_gentle(route):
                continue
            if not self._edge_route_is_clear(route, edge, existing_routes):
                continue
            valid_routes.append(route)

        if valid_routes:
            return min(valid_routes, key=self._route_score)

        visible_left, visible_right, visible_top, visible_bottom = (
            self._visible_world_bounds()
        )
        view_margin = self.ROUTE_MARGIN / getattr(
            self, "zoom_scale", 1.0
        )
        perimeter_candidates = self._perimeter_route_candidates(
            first_stub,
            second_stub,
            visible_left + view_margin,
            visible_right - view_margin,
            visible_top + view_margin,
            visible_bottom - view_margin,
        )
        for middle in perimeter_candidates:
            route = self._chamfer_route(
                self._simplify_points([first, *middle, second])
            )
            if route is None or not self._turns_are_gentle(route):
                continue
            if self._edge_route_is_clear(route, edge, existing_routes):
                valid_routes.append(route)

        return min(valid_routes, key=self._route_score) if valid_routes else None

    def _candidate_middle_routes(
        self,
        start: tuple[float, float],
        goal: tuple[float, float],
        existing_routes: list[list[tuple[float, float]]],
    ) -> list[list[tuple[float, float]]]:
        """Return direct and obstacle-local octilinear route candidates."""
        left, right, top, bottom = self._local_detour_bounds(
            start, goal, existing_routes
        )
        middle_x = self._snap((start[0] + goal[0]) / 2)
        middle_y = self._snap((start[1] + goal[1]) / 2)

        candidates = self._octilinear_options(start, goal)
        candidates.extend(
            [
                [start, (start[0], goal[1]), goal],
                [start, (goal[0], start[1]), goal],
                [start, (start[0], top), (goal[0], top), goal],
                [start, (start[0], bottom), (goal[0], bottom), goal],
                [start, (left, start[1]), (left, goal[1]), goal],
                [start, (right, start[1]), (right, goal[1]), goal],
                [start, (start[0], middle_y), (goal[0], middle_y), goal],
                [start, (middle_x, start[1]), (middle_x, goal[1]), goal],
            ]
        )
        candidates.extend(
            self._perimeter_route_candidates(
                start, goal, left, right, top, bottom
            )
        )

        unique = {}
        for candidate in candidates:
            simplified = self._simplify_points(candidate)
            unique[tuple(simplified)] = simplified
        return list(unique.values())

    def _local_detour_bounds(
        self,
        start: tuple[float, float],
        goal: tuple[float, float],
        existing_routes: list[list[tuple[float, float]]],
    ) -> tuple[float, float, float, float]:
        """Bound a detour around obstacles near the desired connection."""
        relevance = self.NODE_CLEARANCE + self.EDGE_CLEARANCE
        corridor_left = min(start[0], goal[0]) - relevance
        corridor_right = max(start[0], goal[0]) + relevance
        corridor_top = min(start[1], goal[1]) - relevance
        corridor_bottom = max(start[1], goal[1]) + relevance

        left = corridor_left
        right = corridor_right
        top = corridor_top
        bottom = corridor_bottom

        included_nodes = set()
        for node_id, node in self.nodes.items():
            if not (
                corridor_left <= node.x <= corridor_right
                and corridor_top <= node.y <= corridor_bottom
            ):
                continue
            included_nodes.add(node_id)
            left = min(left, node.x - relevance)
            right = max(right, node.x + relevance)
            top = min(top, node.y - relevance)
            bottom = max(bottom, node.y + relevance)

        route_padding = self.EDGE_CLEARANCE * 2
        for route in existing_routes:
            route_left = min(point[0] for point in route)
            route_right = max(point[0] for point in route)
            route_top = min(point[1] for point in route)
            route_bottom = max(point[1] for point in route)
            intersects_corridor = not (
                route_right < corridor_left
                or route_left > corridor_right
                or route_bottom < corridor_top
                or route_top > corridor_bottom
            )
            if not intersects_corridor:
                continue
            left = min(left, route_left - route_padding)
            right = max(right, route_right + route_padding)
            top = min(top, route_top - route_padding)
            bottom = max(bottom, route_bottom + route_padding)

        changed = True
        while changed:
            changed = False
            boundary = (
                ((left, top), (right, top)),
                ((right, top), (right, bottom)),
                ((right, bottom), (left, bottom)),
                ((left, bottom), (left, top)),
            )
            for node_id, node in self.nodes.items():
                if node_id in included_nodes:
                    continue
                distance = min(
                    self._point_segment_distance(
                        (node.x, node.y), first, second
                    )
                    for first, second in boundary
                )
                if distance >= relevance:
                    continue
                included_nodes.add(node_id)
                left = min(left, node.x - relevance)
                right = max(right, node.x + relevance)
                top = min(top, node.y - relevance)
                bottom = max(bottom, node.y + relevance)
                changed = True

        visible_left, visible_right, visible_top, visible_bottom = (
            self._visible_world_bounds()
        )
        view_margin = self.ROUTE_MARGIN / getattr(
            self, "zoom_scale", 1.0
        )
        return (
            max(visible_left + view_margin, left),
            min(visible_right - view_margin, right),
            max(visible_top + view_margin, top),
            min(visible_bottom - view_margin, bottom),
        )

    @staticmethod
    def _perimeter_route_candidates(
        start: tuple[float, float],
        goal: tuple[float, float],
        left: float,
        right: float,
        top: float,
        bottom: float,
    ) -> list[list[tuple[float, float]]]:
        """Offer simple clockwise and counterclockwise boundary detours."""
        start_ports = (
            (start[0], top),
            (right, start[1]),
            (start[0], bottom),
            (left, start[1]),
        )
        goal_ports = (
            (goal[0], top),
            (right, goal[1]),
            (goal[0], bottom),
            (left, goal[1]),
        )
        clockwise_corners = (
            (right, top),
            (right, bottom),
            (left, bottom),
            (left, top),
        )
        counterclockwise_corners = (
            (left, top),
            (right, top),
            (right, bottom),
            (left, bottom),
        )

        candidates = []
        for start_side in range(4):
            for goal_side in range(4):
                for step, corners in (
                    (1, clockwise_corners),
                    (-1, counterclockwise_corners),
                ):
                    points = [start, start_ports[start_side]]
                    side = start_side
                    while side != goal_side:
                        points.append(corners[side])
                        side = (side + step) % 4
                    points.extend([goal_ports[goal_side], goal])
                    candidates.append(points)
        return candidates

    @classmethod
    def _route_score(cls, route: list[tuple[float, float]]) -> tuple:
        """Prefer the fewest direction changes, then the shortest route."""
        directions = [
            (cls._sign(second[0] - first[0]), cls._sign(second[1] - first[1]))
            for first, second in zip(route, route[1:])
        ]
        direction_pairs = list(zip(directions, directions[1:]))
        bends = sum(first != second for first, second in direction_pairs)
        lengths = [
            hypot(second[0] - first[0], second[1] - first[1])
            for first, second in zip(route, route[1:])
        ]
        interior_lengths = lengths[1:-1] or lengths
        shortest_run = min(interior_lengths, default=0.0)
        return bends, sum(lengths), -shortest_run

    @classmethod
    def _chamfer_route(
        cls, route: list[tuple[float, float]]
    ) -> list[tuple[float, float]] | None:
        """Replace each 90-degree corner with two 45-degree turns."""
        route = cls._simplify_points(route)
        if len(route) < 3:
            return route

        result = [route[0]]
        for previous, corner, following in zip(
            route, route[1:], route[2:]
        ):
            incoming = (
                cls._sign(corner[0] - previous[0]),
                cls._sign(corner[1] - previous[1]),
            )
            outgoing = (
                cls._sign(following[0] - corner[0]),
                cls._sign(following[1] - corner[1]),
            )
            turn_steps = cls._turn_steps(incoming, outgoing)
            if turn_steps <= 1:
                result.append(corner)
                continue
            if turn_steps != 2:
                return None

            incoming_run = max(
                abs(corner[0] - previous[0]),
                abs(corner[1] - previous[1]),
            )
            outgoing_run = max(
                abs(following[0] - corner[0]),
                abs(following[1] - corner[1]),
            )
            cut = min(
                cls.CORNER_CUT,
                incoming_run / 3,
                outgoing_run / 3,
            )
            if cut <= 0:
                return None
            result.extend(
                [
                    (
                        corner[0] - incoming[0] * cut,
                        corner[1] - incoming[1] * cut,
                    ),
                    (
                        corner[0] + outgoing[0] * cut,
                        corner[1] + outgoing[1] * cut,
                    ),
                ]
            )
        result.append(route[-1])
        return cls._simplify_points(result)

    @classmethod
    def _turns_are_gentle(cls, route: list[tuple[float, float]]) -> bool:
        """Return whether every heading change is at most 45 degrees."""
        directions = [
            (cls._sign(second[0] - first[0]), cls._sign(second[1] - first[1]))
            for first, second in zip(route, route[1:])
        ]
        return all(
            cls._turn_steps(first, second) <= 1
            for first, second in zip(directions, directions[1:])
        )

    @staticmethod
    def _turn_steps(
        first: tuple[int, int], second: tuple[int, int]
    ) -> int:
        """Return the smaller heading difference in 45-degree increments."""
        direction_indices = {
            (1, 0): 0,
            (1, 1): 1,
            (0, 1): 2,
            (-1, 1): 3,
            (-1, 0): 4,
            (-1, -1): 5,
            (0, -1): 6,
            (1, -1): 7,
        }
        difference = abs(
            direction_indices[first] - direction_indices[second]
        )
        return min(difference, 8 - difference)

    @staticmethod
    def _octilinear_options(
        first: tuple[float, float], second: tuple[float, float]
    ) -> list[list[tuple[float, float]]]:
        """Return both minimum-bend octilinear paths between two points."""
        x1, y1 = first
        x2, y2 = second
        dx, dy = x2 - x1, y2 - y1
        if dx == 0 or dy == 0 or abs(dx) == abs(dy):
            return [[first, second]]
        if abs(dx) > abs(dy):
            offset = (1 if dx > 0 else -1) * abs(dy)
            return [
                [first, (x1 + offset, y2), second],
                [first, (x2 - offset, y1), second],
            ]
        offset = (1 if dy > 0 else -1) * abs(dx)
        return [
            [first, (x2, y1 + offset), second],
            [first, (x1, y2 - offset), second],
        ]

    def _edge_route_is_clear(
        self,
        route: list[tuple[float, float]],
        edge: EditorEdge,
        existing_routes: list[list[tuple[float, float]]],
    ) -> bool:
        final_segment = len(route) - 2
        for segment_index, (first, second) in enumerate(
            zip(route, route[1:])
        ):
            ignored_nodes = set()
            if segment_index <= 1:
                ignored_nodes.add(edge.first[0])
            if segment_index >= final_segment - 1:
                ignored_nodes.add(edge.second[0])
            if not self._segment_clear(
                first,
                second,
                existing_routes,
                ignored_nodes=ignored_nodes,
            ):
                return False
        return True

    def _segment_clear(
        self,
        first: tuple[float, float],
        second: tuple[float, float],
        existing_routes: list[list[tuple[float, float]]],
        ignored_nodes: set[int] | None = None,
    ) -> bool:
        ignored_nodes = ignored_nodes or set()
        for node_id, node in self.nodes.items():
            if node_id in ignored_nodes:
                continue
            distance = self._point_segment_distance(
                (node.x, node.y), first, second
            )
            if distance < self.NODE_CLEARANCE:
                return False

        for route in existing_routes:
            for route_first, route_second in zip(route, route[1:]):
                if self._segment_distance(
                    first, second, route_first, route_second
                ) < self.EDGE_CLEARANCE:
                    return False
        return True

    @classmethod
    def _segment_distance(
        cls,
        first_a: tuple[float, float],
        first_b: tuple[float, float],
        second_a: tuple[float, float],
        second_b: tuple[float, float],
    ) -> float:
        if cls._segments_intersect(first_a, first_b, second_a, second_b):
            return 0.0
        return min(
            cls._point_segment_distance(first_a, second_a, second_b),
            cls._point_segment_distance(first_b, second_a, second_b),
            cls._point_segment_distance(second_a, first_a, first_b),
            cls._point_segment_distance(second_b, first_a, first_b),
        )

    @staticmethod
    def _point_segment_distance(
        point: tuple[float, float],
        first: tuple[float, float],
        second: tuple[float, float],
    ) -> float:
        dx = second[0] - first[0]
        dy = second[1] - first[1]
        if dx == 0 and dy == 0:
            return hypot(point[0] - first[0], point[1] - first[1])
        projection = (
            (point[0] - first[0]) * dx + (point[1] - first[1]) * dy
        ) / (dx * dx + dy * dy)
        projection = max(0.0, min(1.0, projection))
        nearest = (first[0] + projection * dx, first[1] + projection * dy)
        return hypot(point[0] - nearest[0], point[1] - nearest[1])

    @staticmethod
    def _segments_intersect(
        first_a: tuple[float, float],
        first_b: tuple[float, float],
        second_a: tuple[float, float],
        second_b: tuple[float, float],
    ) -> bool:
        def orientation(a, b, c):
            value = (b[0] - a[0]) * (c[1] - a[1]) - (
                b[1] - a[1]
            ) * (c[0] - a[0])
            return (value > 0) - (value < 0)

        def on_segment(a, b, point):
            return (
                min(a[0], b[0]) <= point[0] <= max(a[0], b[0])
                and min(a[1], b[1]) <= point[1] <= max(a[1], b[1])
            )

        first_orientation = orientation(first_a, first_b, second_a)
        second_orientation = orientation(first_a, first_b, second_b)
        third_orientation = orientation(second_a, second_b, first_a)
        fourth_orientation = orientation(second_a, second_b, first_b)
        if (
            first_orientation != second_orientation
            and third_orientation != fourth_orientation
        ):
            return True
        return (
            first_orientation == 0 and on_segment(first_a, first_b, second_a)
        ) or (
            second_orientation == 0 and on_segment(first_a, first_b, second_b)
        ) or (
            third_orientation == 0 and on_segment(second_a, second_b, first_a)
        ) or (
            fourth_orientation == 0 and on_segment(second_a, second_b, first_b)
        )

    @staticmethod
    def _simplify_points(
        points: list[tuple[float, float]],
    ) -> list[tuple[float, float]]:
        result: list[tuple[float, float]] = []
        for point in points:
            if result and point == result[-1]:
                continue
            if len(result) >= 2:
                first, middle = result[-2], result[-1]
                first_direction = (
                    TopologicalGraphEditor._sign(middle[0] - first[0]),
                    TopologicalGraphEditor._sign(middle[1] - first[1]),
                )
                second_direction = (
                    TopologicalGraphEditor._sign(point[0] - middle[0]),
                    TopologicalGraphEditor._sign(point[1] - middle[1]),
                )
                if first_direction == second_direction:
                    result[-1] = point
                    continue
            result.append(point)
        return result

    @staticmethod
    def _sign(value: float) -> int:
        return (value > 0) - (value < 0)

    def _snap(self, value: float) -> int:
        return round(value / self.GRID) * self.GRID

    def _bounded_node_position(
        self, x: float, y: float
    ) -> tuple[int, int]:
        """Snap a node to the grid and keep all of its handles on canvas."""
        left, right, top, bottom = self._visible_world_bounds()
        padding = self.NODE_CLEARANCE + self.ROUTE_MARGIN
        bounded_x = max(left + padding, min(right - padding, self._snap(x)))
        bounded_y = max(top + padding, min(bottom - padding, self._snap(y)))
        return int(bounded_x), int(bounded_y)

    def _node_position_is_clear(
        self,
        moving_node_id: int | None,
        x: float,
        y: float,
    ) -> bool:
        """Return whether a node center is safely separated from other nodes."""
        return all(
            node_id == moving_node_id
            or hypot(node.x - x, node.y - y) >= self.MIN_NODE_SPACING
            for node_id, node in self.nodes.items()
        )


def main() -> None:
    """Launch the interactive diagram editor."""
    root = tk.Tk()
    TopologicalGraphEditor(root)
    root.mainloop()


if __name__ == "__main__":
    main()
