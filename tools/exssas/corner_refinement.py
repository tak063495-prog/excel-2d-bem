"""Local refinement of straight quadratic panels and incident plastic cells."""
from copy import deepcopy

import numpy as np


def _area2(a, b, c):
    ab, ac = b-a, c-a
    return ab[0]*ac[1]-ab[1]*ac[0]


def _quality(triangle):
    """Prefer a diagonal with a larger minimum area/squared-edge ratio."""
    t = np.asarray(triangle)
    return abs(_area2(*t))/np.sum((np.roll(t, -1, axis=0)-t)**2)


def _refine_triangle(tri, index, fraction):
    a, b, c = np.roll(tri, -index, axis=0)
    d = a+fraction*(b-a)
    e = a+fraction*(c-a)
    options = [[(d, b, c), (d, c, e)], [(d, b, e), (b, c, e)]]
    best = max(options, key=lambda pair: min(map(_quality, pair)))
    cells = [(a, d, e)]+best
    if any(_area2(*t)*np.sign(_area2(a, b, c)) <= 0 for t in cells):
        raise ValueError("Degenerate plastic support after refinement")
    return cells


def _split_boundary(region, point, levels, fraction):
    vertices = np.asarray(region["vertices"], float)
    elements = region["elements"]
    if (vertices.ndim != 2 or vertices.shape[1] != 2 or not elements
            or not np.isfinite(vertices).all()):
        raise ValueError("Malformed boundary")
    ids = np.flatnonzero(np.linalg.norm(vertices-point, axis=1) <= 1e-10)
    if len(ids) != 1:
        raise ValueError("Point must be an existing boundary vertex")
    corner = int(ids[0])
    for panel in elements:
        if len(panel) != 3 or any(type(i) is not int or not 0 <= i < len(vertices) for i in panel):
            raise ValueError("Invalid quadratic boundary element")
        a, mid, b = vertices[panel]
        if np.linalg.norm(b-a) <= 1e-10 or np.linalg.norm(mid-(a+b)/2) > 1e-10:
            raise ValueError("Degenerate, curved or off-centre boundary panel")
    if any(sum(e[k] == corner for e in elements) != 1 for k in (0, 2)):
        raise ValueError("Corner requires one incoming and one outgoing panel")

    # Retain connectivity by original endpoint ID. A new midpoint is private
    # to its panel. Do not merge coincident vertices by rounding coordinates.
    nodes, panels, mapping, endpoints = [], [], [], {}

    def node(x):
        nodes.append(x.tolist())
        return len(nodes)-1

    cuts = np.r_[0., fraction**np.arange(levels, -1, -1)]
    for a, mid, b in elements:
        if a not in endpoints:
            endpoints[a] = node(vertices[a])
        start = endpoints[a]
        mapping.append([])
        limits = cuts if a == corner else 1-cuts[::-1] if b == corner else [0., 1.]
        for left, right in zip(limits[:-1], limits[1:]):
            x = vertices[a]+left*(vertices[b]-vertices[a])
            y = vertices[a]+right*(vertices[b]-vertices[a])
            if np.linalg.norm(y-x) <= 1e-10:
                raise ValueError("Degenerate boundary after refinement")
            center = node(vertices[mid] if len(limits) == 2 else (x+y)/2)
            if right == 1.:
                if b not in endpoints:
                    endpoints[b] = node(vertices[b])
                end = endpoints[b]
            else:
                end = node(y)
            mapping[-1].append(len(panels))
            panels.append([start, center, end])
            start = end
    for bc in region["boundary_conditions"]:
        if any(type(i) is not int or not 0 <= i < len(elements) for i in bc["elements"]):
            raise ValueError("Invalid boundary condition element index")
        bc["elements"] = [j for i in bc["elements"] for j in mapping[i]]
    region.update(vertices=nodes, elements=panels)
    return vertices[corner]


def refine_corner(model, point, *, levels=1, fraction=.5):
    """Refine the full vertex fan without changing its opposite edges or loads."""
    if type(levels) is not int or not 1 <= levels <= 8:
        raise ValueError("levels must be an integer in [1, 8]")
    if not np.isfinite(fraction) or not 0 < fraction < 1:
        raise ValueError("fraction must be finite and in (0, 1)")
    point = np.asarray(point, float)
    if point.shape != (2,) or not np.isfinite(point).all():
        raise ValueError("point must be a finite 2D coordinate")
    if (model.get("dimension") != 2 or model.get("element_order") != 2
            or len(model.get("regions", [])) != 1 or model.get("interfaces")):
        raise ValueError("Only one quadratic 2D region without interfaces is supported")
    out = deepcopy(model)
    region = out["regions"][0]
    corner = _split_boundary(region, point, levels, fraction)
    for _ in range(levels):
        refined = []
        for support in region["plastic_support"]:
            tri = np.asarray(support["vertices"], float)
            if tri.shape != (3, 2) or not np.isfinite(tri).all() or _area2(*tri) == 0.:
                raise ValueError("Malformed plastic support")
            ids = np.flatnonzero(np.linalg.norm(tri-corner, axis=1) <= 1e-10)
            if not len(ids):
                refined.append(support)
                continue
            for t in _refine_triangle(tri, int(ids[0]), fraction):
                refined.append(dict(deepcopy(support), vertices=np.asarray(t).tolist()))
        if len(refined) == len(region["plastic_support"]):
            raise ValueError("Corner has no incident plastic support")
        if len(refined) > 32:
            raise ValueError("Corner refinement exceeds the 32-cell limit")
        region["plastic_support"] = refined
    return out
