"""Straight boundary-panel construction and slope search geometry."""
import numpy as np

from .search import SlipGraph


def _side_parameters(start, end, spacing, refine):
    """Panel break parameters in [0, 1] for one straight side.

    Without ``refine`` this is the original uniform division. With
    ``refine=(points, end_spacing, grading)`` the local panel length is
    min(spacing, end_spacing + grading * distance to the nearest refine
    point). The division is built in a direction-independent order so that
    the two faces of an interface get identical break points. ``refine`` may
    also be a list of such tuples; the smallest local length applies.
    """
    length = np.linalg.norm(end - start)
    if refine is None:
        count = max(1, int(np.ceil(length / spacing - 1e-12)))
        return np.linspace(0, 1, count + 1)
    rules = [refine] if not isinstance(refine, list) else refine
    rules = [(np.asarray(t, dtype=float).reshape(-1, 2), h, g) for t, h, g in rules]
    flip = tuple(end) < tuple(start)
    a, b = (end, start) if flip else (start, end)
    size = lambda s: min([spacing] + [h + g * np.min(np.linalg.norm(t - (a + (b - a) * s / length), axis=1))
                                      for t, h, g in rules])
    marks = [0.]
    while marks[-1] < length * (1 - 1e-12):
        step = size(marks[-1])
        # Midpoint correction keeps the grading symmetric about the target.
        step = size(min(length, marks[-1] + step / 2))
        marks.append(marks[-1] + step)
    marks = np.asarray(marks) * (length / marks[-1])
    params = marks / length
    return 1 - params[::-1] if flip else params


def polygon_region(name, vertices, conditions, material, spacing, refine=None):
    """Build a CCW discontinuous quadratic boundary; None denotes an interface.

    ``refine`` optionally grades panels toward given points (see
    ``_side_parameters``); the default keeps uniform panels.
    """
    polygon = np.asarray(vertices, dtype=float)
    if len(polygon) != len(conditions) or not np.isfinite(spacing) or spacing <= 0:
        raise ValueError("Provide one condition per polygon side and positive panel spacing.")
    signed_area = np.sum(polygon[:, 0] * np.roll(polygon[:, 1], -1) -
                         polygon[:, 1] * np.roll(polygon[:, 0], -1)) / 2
    if signed_area <= 0:
        raise ValueError("Counterclockwise polygon required.")
    geometry, elements, bcs, sides = [polygon[0].tolist()], [], [], []
    previous = 0
    for index, (start, condition) in enumerate(zip(polygon, conditions)):
        end = polygon[(index + 1) % len(polygon)]
        if refine is None:  # original uniform division, bit-for-bit
            count = max(1, int(np.ceil(np.linalg.norm(end - start) / spacing - 1e-12)))
            points = np.linspace(start, end, count + 1)
        else:
            params = _side_parameters(start, end, spacing, refine)
            count = len(params) - 1
            points = start + params[:, None] * (end - start)
            points[-1] = end
        sides.append(list(range(len(elements), len(elements) + count)))
        for segment, (a, b) in enumerate(zip(points[:-1], points[1:])):
            middle = len(geometry)
            geometry.append(((a + b) / 2).tolist())
            final = index == len(polygon) - 1 and segment == count - 1
            endpoint = 0 if final else len(geometry)
            if not final:
                geometry.append(b.tolist())
            elements.append([previous, middle, endpoint])
            previous = endpoint
        if condition is not None:
            kinds, values = condition
            bcs.append(dict(elements=sides[-1], type=list(kinds), values=values))
    return dict(name=name, vertices=geometry, elements=elements,
                material=dict(material), boundary_conditions=bcs), sides


def surface_graph(surface, spacing, starts, exits, *, floor=0, max_slope=2, reach=1, order=3,
                  band=None, sample_spacing=None, singular_points=None):
    """Sample x-monotone candidates below a piecewise-linear ground profile.

    Entry and exit ranges are inclusive. All vertices between them lie below
    the ground and above the floor. Edge interiors are checked at both Gauss
    samples and ground breakpoints.

    ``reach`` is the number of preceding columns a vertex may connect to.
    ``reach=1`` (the default) reproduces the 2026-12-05 graph exactly, whose
    edge slopes are limited to multiples of one grid step per column
    (0, +-1, +-2 for ``max_slope=2``). Larger values add the slopes
    k/m for column distances m <= reach, so the admissible directions become
    dense without changing the grid. The slope limit applies to every edge.
    ``order`` is the Gauss order per edge (default 3, unchanged).
    ``band=(line, halfwidth)`` keeps only interior vertices within the vertical
    distance ``halfwidth`` of an x-monotone polyline ``line`` and ground
    endpoints within ``halfwidth`` (in x) of the line ends. It is used for
    local refinement around a previous path; ``None`` keeps the full grid.
    ``sample_spacing`` switches each edge to a composite Gauss rule with
    sub-segments of at most that length, shortened near ``singular_points``
    (default: the interior ground breakpoints, i.e. crest and toe corners).
    ``None`` keeps one ``order``-point rule per edge (unchanged).
    """
    surface = np.asarray(surface, dtype=float)
    if (surface.ndim != 2 or surface.shape[1] != 2 or len(surface) < 2
            or not np.isfinite(surface).all() or np.any(np.diff(surface[:, 0]) <= 0)
            or not np.isfinite([spacing, floor, max_slope]).all() or min(spacing, max_slope) <= 0
            or int(reach) != reach or reach < 1):
        raise ValueError("Provide an increasing x ground profile and positive grid controls.")
    xmin, xmax = starts[0], exits[1]
    columns = np.linspace(xmin, xmax, int(np.ceil((xmax - xmin) / spacing)) + 1)
    ground = lambda x: np.interp(x, surface[:, 0], surface[:, 1])
    points, edges, first, last, history = [], [], [], [], []
    if band is not None:
        band_line, halfwidth = np.asarray(band[0], dtype=float), float(band[1])
        if (band_line.ndim != 2 or band_line.shape[1] != 2 or len(band_line) < 2
                or np.any(np.diff(band_line[:, 0]) <= 0) or not halfwidth > 0):
            raise ValueError("A band needs an increasing x polyline and a positive half-width.")
    for x in columns:
        top = float(ground(x))
        levels = list(np.arange(floor + spacing, top - spacing * .4, spacing))
        at_start, at_end = starts[0] <= x <= starts[1], exits[0] <= x <= exits[1]
        if band is not None:
            centre = np.interp(x, band_line[:, 0], band_line[:, 1])
            inside_x = band_line[0, 0] - halfwidth <= x <= band_line[-1, 0] + halfwidth
            levels = [y for y in levels if inside_x and abs(y - centre) <= halfwidth + 1e-12]
            at_start = at_start and abs(x - band_line[0, 0]) <= halfwidth + 1e-12
            at_end = at_end and abs(x - band_line[-1, 0]) <= halfwidth + 1e-12
        if at_start or at_end:
            levels.append(top)
            (first if at_start else last).append(len(points) + len(levels) - 1)
        current = []
        for y in levels:
            right = len(points)
            points.append((x, y))
            current.append(right)
            # Nearest column first: for reach=1 the edge order is unchanged.
            for previous in reversed(history[-int(reach):]):
                for left in previous:
                    a, b = points[left]
                    if abs(y - b) > max_slope * (x - a) or (left in first and right in last):
                        continue
                    knots = surface[(a < surface[:, 0]) & (surface[:, 0] < x), 0]
                    test = np.r_[knots, a + (x - a) * np.array([.1127, .5, .8873])]
                    if np.all(b + (y - b) * (test - a) / (x - a) < ground(test) - 1e-9):
                        edges.append((left, right))
        history.append(current)
    if singular_points is None:
        singular_points = surface[1:-1]
    return SlipGraph(points, edges, first, last, order=order, sample_spacing=sample_spacing,
                     singular_points=singular_points if sample_spacing is not None else ())


def cut_model(vertices, conditions, line, material, spacing, *, end_spacing=None, grading=.5,
              interface_spacing=None):
    """Split a simple slope polygon along a left-to-right ground-to-ground cut.

    ``end_spacing`` optionally grades panels of both regions toward the two
    cut endpoints (local length end_spacing + grading * distance, capped by
    ``spacing``). ``interface_spacing`` likewise grades toward the whole cut
    (panels of about that length along the interface). The defaults keep
    uniform panels.

    The exterior arc from the right endpoint to the left endpoint bounds the
    upper body. Each interface segment is meshed in both directions, paired
    according to its physical positions.
    """
    polygon, line = np.asarray(vertices, float), np.asarray(line, float)
    if (line.ndim != 2 or line.shape[1] != 2 or len(line) < 2
            or not np.isfinite(line).all() or np.any(np.diff(line[:, 0]) <= 0)
            or len(polygon) != len(conditions)):
        raise ValueError("An increasing x cut with two exterior endpoints is required.")
    scale = np.ptp(polygon, axis=0).max()
    tolerance = 1e-9 * scale
    boundary, tags, indices = [], [], {}
    for i, vertex in enumerate(polygon):
        end = polygon[(i + 1) % len(polygon)]
        side = end - vertex
        intersections = [(0., vertex, None)]
        for k, point in enumerate(line[[0, -1]]):
            param = (point - vertex) @ side / (side @ side)
            if (-tolerance / np.linalg.norm(side) <= param < 1 - tolerance / np.linalg.norm(side)
                    and np.linalg.norm(vertex + param * side - point) <= tolerance):
                if np.linalg.norm(vertex - point) <= tolerance:
                    intersections[0] = (0., point, k)
                else:
                    intersections.append((param, point, k))
        for _, point, endpoint in sorted(intersections, key=lambda item: item[0]):
            if endpoint is not None:
                indices[endpoint] = len(boundary)
            boundary.append(point)
            tags.append(conditions[i])
    if len(indices) != 2:
        raise ValueError("Both cut endpoints must be on the exterior.")
    # Check every cut/boundary segment intersection, including intermediate
    # contact with exterior vertices. Only the two ends may touch.
    for a, b in zip(line[:-1], line[1:]):
        tangent = b - a
        for i, c in enumerate(polygon):
            d = polygon[(i + 1) % len(polygon)]
            side = d - c
            system = np.column_stack([tangent, -side])
            if abs(np.linalg.det(system)) <= 1e-12 * np.linalg.norm(tangent) * np.linalg.norm(side):
                if abs(np.linalg.det(np.stack([tangent, c-a]))) <= tolerance * np.linalg.norm(tangent):
                    coord = (np.stack([c, d]) - a) @ tangent / (tangent @ tangent)
                    if min(1, coord.max()) - max(0, coord.min()) > 1e-9:
                        raise ValueError("An internal cut cannot overlap the exterior.")
                continue
            s, t = np.linalg.solve(system, c - a)
            if -1e-9 <= s <= 1 + 1e-9 and -1e-9 <= t <= 1 + 1e-9:
                point = a + s * tangent
                if np.min(np.linalg.norm(line[[0, -1]] - point, axis=1)) > tolerance:
                    raise ValueError("An internal cut cannot cross or touch the exterior.")
    def arc(begin, end):
        return [(begin + k) % len(boundary) for k in range((end - begin) % len(boundary))]

    count = len(line) - 1
    def region(name, path, begin, end):
        exterior = arc(begin, end)
        vertices = [*path, *(boundary[i] for i in exterior[1:])]
        bc = [None] * count + [tags[i] for i in exterior]
        refine = []
        if end_spacing is not None:
            refine.append((line[[0, -1]], end_spacing, grading))
        if interface_spacing is not None:
            dense = np.concatenate([np.linspace(p, q, max(2, int(np.ceil(np.linalg.norm(q - p) / (interface_spacing / 4)))) + 1)
                                    for p, q in zip(line[:-1], line[1:])])
            refine.append((dense, interface_spacing, grading))
        refine = refine or None
        spec, sides = polygon_region(name, vertices, bc, material, spacing, refine)
        return spec, [panel for panels in sides[:count] for panel in panels]

    upper, a = region("upper", line, indices[1], indices[0])
    lower, b = region("lower", line[::-1], indices[0], indices[1])
    return dict(dimension=2, state="plane_strain", solver=dict(backend="dense"),
                regions=[upper, lower], interfaces=[dict(region_a="upper", region_b="lower",
                                                         elements_a=a, elements_b=b[::-1])])
