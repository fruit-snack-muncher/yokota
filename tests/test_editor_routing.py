"""Regression tests for the interactive editor's edge routing."""

from yokota.editor import EditorEdge, EditorNode, TopologicalGraphEditor


class FixedCanvas:
    """Supply stable canvas dimensions without creating a Tk window."""

    def winfo_width(self):
        return 1200

    def winfo_height(self):
        return 600


def make_editor(nodes):
    """Construct the geometry-only portion of an editor. No GUI is needed."""
    editor = object.__new__(TopologicalGraphEditor)
    editor.canvas = FixedCanvas()
    editor.nodes = {node.identifier: node for node in nodes}
    return editor


def test_simple_edge_prefers_three_long_straight_runs() -> None:
    """Route a representative southeast-to-northwest edge.

    The simple local connection must win over every boundary detour.
    """
    editor = make_editor(
        [
            EditorNode(0, 150, 250, True),
            EditorNode(1, 330, 330, True),
        ]
    )

    route = editor._find_edge_route(EditorEdge(0, (0, "SE"), (1, "NW")), [])

    assert route == [(175, 275), (190, 290), (290, 290), (305, 305)]
    assert editor._turns_are_gentle(route)


def test_collision_detour_keeps_clearance_and_uses_gentle_turns() -> None:
    """Route a vertical edge around an existing horizontal edge.

    The detour must retain the wide clearance without any turn over 45 degrees.
    """
    editor = make_editor(
        [
            EditorNode(0, 100, 300, None),
            EditorNode(1, 700, 300, None),
            EditorNode(2, 400, 80, None),
            EditorNode(3, 400, 520, None),
        ]
    )
    horizontal = editor._find_edge_route(
        EditorEdge(0, (0, "NE"), (1, "NW")), []
    )
    assert horizontal is not None
    vertical = editor._find_edge_route(
        EditorEdge(1, (2, "SW"), (3, "NE")), [horizontal]
    )

    assert vertical is not None
    assert editor._turns_are_gentle(vertical)
    assert max(x for x, _y in vertical) <= (
        max(node.x for node in editor.nodes.values())
        + editor.NODE_CLEARANCE
        + editor.EDGE_CLEARANCE
    )
    assert min(
        editor._segment_distance(a, b, c, d)
        for a, b in zip(horizontal, horizontal[1:])
        for c, d in zip(vertical, vertical[1:])
    ) >= editor.EDGE_CLEARANCE


def test_self_loop_stays_near_its_own_vertex() -> None:
    """Route a loop between two ports of the same graph vertex.

    Unrelated distant nodes must not enlarge the loop's detour envelope.
    """
    center_x, center_y = 500, 300
    editor = make_editor(
        [
            EditorNode(0, center_x, center_y, None),
            EditorNode(1, 150, 100, True),
            EditorNode(2, 1000, 500, False),
        ]
    )

    route = editor._find_edge_route(EditorEdge(0, (0, "NW"), (0, "NE")), [])

    assert route is not None
    assert editor._turns_are_gentle(route)
    loop_radius = editor.NODE_CLEARANCE + editor.SELF_LOOP_MARGIN
    assert min(x for x, _y in route) >= center_x - loop_radius
    assert max(x for x, _y in route) <= center_x + loop_radius
    assert min(y for _x, y in route) >= center_y - loop_radius


def test_edge_routes_past_an_existing_self_loop() -> None:
    """Reproduce the three-edge arrangement that previously failed to route.

    Compact self-loop geometry must leave a legal corridor for the third edge.
    """
    editor = make_editor(
        [
            EditorNode(0, 325, 225, None),
            EditorNode(1, 180, 90, True),
            EditorNode(2, 475, 380, True),
            EditorNode(3, 125, 380, False),
            EditorNode(4, 500, 100, False),
        ]
    )
    edges = (
        EditorEdge(0, (1, "SE"), (0, "NW")),
        EditorEdge(1, (0, "NE"), (0, "SE")),
        EditorEdge(2, (1, "NE"), (4, "SW")),
    )
    routes = []

    for edge in edges:
        route = editor._find_edge_route(edge, routes)
        assert route is not None
        assert editor._turns_are_gentle(route)
        routes.append(route)

    third_route = routes[-1]
    assert all(
        editor._segment_distance(a, b, c, d) >= editor.EDGE_CLEARANCE
        for existing_route in routes[:-1]
        for a, b in zip(existing_route, existing_route[1:])
        for c, d in zip(third_route, third_route[1:])
    )


def test_zoom_transforms_preserve_world_coordinates() -> None:
    """Convert points between a zoomed, panned view and diagram coordinates.

    The camera must not mutate or distort the underlying graph geometry.
    """
    editor = make_editor([])
    editor.zoom_scale = 0.25
    editor.view_x = -600
    editor.view_y = 200
    world_point = (800, 1000)

    screen_point = editor._world_to_screen(world_point)

    assert screen_point == (350, 200)
    assert editor._screen_to_world(*screen_point) == world_point
    assert editor._visible_world_bounds() == (-600, 4200, 200, 2600)


def test_zoomed_out_view_accepts_nodes_in_expanded_world_space() -> None:
    """Place a node near the edge of a zoomed-out view.

    Its accepted world coordinate must extend beyond the unzoomed canvas size.
    """
    editor = make_editor([])
    editor.zoom_scale = 0.25
    editor.view_x = 0
    editor.view_y = 0

    assert editor._bounded_node_position(4300, 2100) == (4300, 2100)


def test_new_edge_can_reroute_an_existing_path() -> None:
    """Add an edge that the one-pass router cannot initially place.

    The repair planner must move an existing route and connect every edge.
    """
    editor = make_editor(
        [
            EditorNode(0, 150, 150, True),
            EditorNode(1, 450, 100, True),
            EditorNode(2, 750, 180, True),
            EditorNode(3, 180, 500, True),
            EditorNode(4, 480, 550, True),
            EditorNode(5, 760, 480, True),
        ]
    )
    edges = (
        EditorEdge(0, (5, "NW"), (4, "SW")),
        EditorEdge(1, (0, "SE"), (2, "NW")),
        EditorEdge(2, (2, "SE"), (2, "SW")),
        EditorEdge(3, (4, "SE"), (0, "NE")),
        EditorEdge(4, (3, "SE"), (5, "SE")),
    )
    old_routes = {}
    reserved = []
    for edge in edges[:-1]:
        route = editor._find_edge_route(edge, reserved)
        assert route is not None
        old_routes[edge.identifier] = route
        reserved.append(route)
    assert editor._find_edge_route(edges[-1], reserved) is None

    editor.edges = {edge.identifier: edge for edge in edges}
    editor.current_routes = old_routes
    editor.unrouted_edges = []
    routes, failures = editor._reroute_for_new_edge(edges[-1].identifier)

    assert failures == []
    assert set(routes) == {0, 1, 2, 3, 4}
    assert routes[3] != old_routes[3]
    assert all(
        not editor._routes_collide(first_route, second_route)
        for first_index, first_route in routes.items()
        for second_index, second_route in routes.items()
        if first_index < second_index
    )
