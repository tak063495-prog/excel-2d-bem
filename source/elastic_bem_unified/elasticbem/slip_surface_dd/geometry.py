"""Straight boundary-panel construction and slope search geometry."""
import numpy as np

from .search import SlipGraph


def polygon_region(name, vertices, conditions, material, spacing):
    """Build a CCW discontinuous quadratic boundary; None denotes an interface."""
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
        count = max(1, int(np.ceil(np.linalg.norm(end - start) / spacing - 1e-12)))
        sides.append(list(range(len(elements), len(elements) + count)))
        points = np.linspace(start, end, count + 1)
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


def surface_graph(surface, spacing, starts, exits, *, floor=0, max_slope=2):
    """Sample x-monotone candidates below a piecewise-linear ground profile.

    Entry and exit ranges are inclusive. All vertices between them lie below
    the ground and above the floor. Edge interiors are checked at both Gauss
    samples and ground breakpoints.
    """
    surface = np.asarray(surface, dtype=float)
    if (surface.ndim != 2 or surface.shape[1] != 2 or len(surface) < 2
            or not np.isfinite(surface).all() or np.any(np.diff(surface[:, 0]) <= 0)
            or not np.isfinite([spacing, floor, max_slope]).all() or min(spacing, max_slope) <= 0):
        raise ValueError("Provide an increasing x ground profile and positive grid controls.")
    xmin, xmax = starts[0], exits[1]
    columns = np.linspace(xmin, xmax, int(np.ceil((xmax - xmin) / spacing)) + 1)
    ground = lambda x: np.interp(x, surface[:, 0], surface[:, 1])
    points, edges, first, last, previous = [], [], [], [], []
    for x in columns:
        top = float(ground(x))
        levels = list(np.arange(floor + spacing, top - spacing * .4, spacing))
        at_start, at_end = starts[0] <= x <= starts[1], exits[0] <= x <= exits[1]
        if at_start or at_end:
            levels.append(top)
            (first if at_start else last).append(len(points) + len(levels) - 1)
        current = []
        for y in levels:
            right = len(points)
            points.append((x, y))
            current.append(right)
            for left in previous:
                a, b = points[left]
                if abs(y - b) > max_slope * (x - a) or (left in first and right in last):
                    continue
                knots = surface[(a < surface[:, 0]) & (surface[:, 0] < x), 0]
                test = np.r_[knots, a + (x - a) * np.array([.1127, .5, .8873])]
                if np.all(b + (y - b) * (test - a) / (x - a) < ground(test) - 1e-9):
                    edges.append((left, right))
        previous = current
    return SlipGraph(points, edges, first, last)
