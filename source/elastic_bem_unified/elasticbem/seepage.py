"""Saturated, steady 2-D Darcy flow on straight-sided BEM regions.

The hydraulic field is solved independently. Its continuous piecewise affine
pressure enters the existing effective-stress body-patch formulation.
"""
from copy import deepcopy
import math
import warnings

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import MatrixRankWarning, spsolve
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import polygonize, unary_union
from shapely.strtree import STRtree
import triangle


def _number(value, name, *, zero=False):
    if (isinstance(value, bool) or not isinstance(value, (float, int))
            or not math.isfinite(value) or value < 0 or (value == 0 and not zero)):
        raise ValueError(f"Invalid {name}")
    return float(value)


def _polygon(spec, order):
    xy = np.asarray(spec["vertices"], float)
    ids = np.asarray(spec["elements"])
    if (order != 2 or xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all()
            or ids.ndim != 2 or ids.shape[1] != 3 or not np.issubdtype(ids.dtype, np.integer)
            or len(ids) < 3 or ids.min() < 0 or ids.max() >= len(xy)):
        raise ValueError("Straight quadratic 2D boundary elements required")
    curves = xy[ids]
    if not np.allclose(curves[:, 1], (curves[:, 0] + curves[:, 2]) / 2, atol=1e-10, rtol=0):
        raise ValueError("Curved hydraulic boundaries are unsupported")
    lines = [LineString(c[[0, 2]]) for c in curves]
    parts = list(polygonize(unary_union(lines)))
    if (len(parts) != 1 or parts[0].interiors or not parts[0].is_valid or parts[0].area <= 0
            or not math.isclose(sum(edge.length for edge in lines), parts[0].length, rel_tol=1e-10)):
        raise ValueError("Each hydraulic region must be a single simple polygon")
    return parts[0]


def _check_bonds(specs, domains, interfaces):
    """Prevent hydraulic continuity across mechanically open or partially tied faces."""
    index = {r["name"]: i for i, r in enumerate(specs)}
    constrained = [{e for rule in r.get("boundary_conditions", []) for e in rule["elements"]}
                   for r in specs]
    declared = {}
    used = set()
    for bond in interfaces:
        a, b = index.get(bond["region_a"]), index.get(bond["region_b"])
        ea, eb = bond["elements_a"], bond["elements_b"]
        if a is None or b is None or a == b or not ea or len(ea) != len(eb):
            raise ValueError("Matching mechanical interface regions and elements required")
        key = tuple(sorted((a, b)))
        for e, f in zip(ea, eb):
            edges = []
            for r, element in ((a, e), (b, f)):
                spec = specs[r]
                if (type(element) is not int or not 0 <= element < len(spec["elements"])
                        or (r, element) in used or element in constrained[r]):
                    raise ValueError("Invalid, duplicated or externally prescribed interface panel")
                used.add((r, element))
                ids = spec["elements"][element]
                edges.append(np.asarray([spec["vertices"][i] for i in (ids[0], ids[-1])]))
            if not np.array_equal(edges[0], edges[1][::-1]):
                raise ValueError("Oppositely oriented, coincident interface panels required")
            declared.setdefault(key, []).append(LineString(edges[0]))
    for a, first in enumerate(domains):
        for b in range(a + 1, len(domains)):
            shared = first.boundary.intersection(domains[b].boundary)
            panels = declared.get((a, b), [])
            if shared.length > 0 or panels:
                cover = unary_union(panels)
                if not panels or shared.symmetric_difference(cover).length > 1e-10 * shared.length:
                    raise ValueError("Every shared hydraulic edge requires full mechanical bonding")


def _boundaries(raw, exterior):
    fixed = []
    for item in raw:
        ends = np.asarray(item["segment"], float)
        heads = np.asarray(item["head"], float)
        if heads.ndim == 0:
            heads = np.repeat(heads, 2)
        if (ends.shape != (2, 2) or heads.shape != (2,)
                or not np.isfinite(ends).all() or not np.isfinite(heads).all()):
            raise ValueError("Finite segment and one or two prescribed heads required")
        line = LineString(ends)
        if line.length == 0 or not exterior.covers(line):
            raise ValueError("Prescribe head on nonzero exterior boundary segments only")
        fixed.append((line, heads))
    if not fixed:
        raise ValueError("A prescribed head is required on every connected component")
    return fixed


def _mesh(domains, fixed, max_area, budget):
    outline = unary_union([p.boundary for p in domains] + [f[0] for f in fixed])
    vertices, index, segments = [], {}, []

    def node(xy):
        if xy not in index:
            index[xy] = len(vertices)
            vertices.append(xy)
        return index[xy]

    for line in getattr(outline, "geoms", [outline]):
        ids = [node(p) for p in line.coords]
        segments.extend(zip(ids, ids[1:]))
    area = sum(p.area for p in domains)
    if area > max_area * budget * (1 + 1e-10) or len(vertices) > 3 * budget:
        raise ValueError("Hydraulic mesh exceeds the triangle budget")
    # Use a fixed-point area format, as Triangle options do not parse exponents.
    area_text = np.format_float_positional(max_area, trim="-")
    result = triangle.triangulate(
        dict(vertices=np.asarray(vertices), segments=np.asarray(segments, dtype=np.int32)),
        f"pQza{area_text}S{budget}")
    if "triangles" not in result:
        raise ValueError("Hydraulic triangulation failed")
    xy, elements = result["vertices"], result["triangles"]
    # Retain triangles inside a material polygon (including non-convex domains).
    tree = STRtree(domains)
    keep, owners = [], []
    for tri in elements:
        cell = Polygon(xy[tri])
        matches = tree.query(cell.centroid, predicate="within")
        if len(matches) == 0:
            continue
        if len(matches) != 1 or not cell.is_valid or cell.area <= 0:
            raise ValueError("Invalid or overlapping hydraulic domains")
        if cell.area > max_area * (1 + 1e-8):
            raise ValueError("Could not meet the requested hydraulic mesh area")
        if cell.difference(domains[matches[0]]).area > 1e-9 * cell.area:
            raise ValueError("Hydraulic cell crosses a material boundary")
        keep.append(tri)
        owners.append(matches[0])
    if not keep or len(keep) > budget:
        raise ValueError("Hydraulic mesh exceeds the triangle budget")
    used, remap = np.unique(keep, return_inverse=True)
    return xy[used], remap.reshape(-1, 3), np.asarray(owners)


def _assemble(xy, cells, conductivity):
    """Linear triangle weak form. Unprescribed outer edges have zero normal flux."""
    x = xy[cells]
    jac = x[:, 1:] - x[:, :1]
    area = np.linalg.det(jac) / 2
    if np.any(area <= 0):
        raise ValueError("Invalid hydraulic triangle orientation")
    # Rows of grads are physical gradients of the three nodal basis functions.
    grads = np.linalg.solve(jac, np.broadcast_to(
        np.array([[-1., 1., 0.], [-1., 0., 1.]]), (len(cells), 2, 3))).transpose(0, 2, 1)
    local = (area * conductivity)[:, None, None] * (grads @ grads.transpose(0, 2, 1))
    matrix = coo_matrix((local.ravel(), (np.repeat(cells, 3, axis=1).ravel(),
                                          np.tile(cells, (1, 3)).ravel())),
                        shape=(len(xy), len(xy))).tocsr()
    return matrix, area, grads


def _prescribed(xy, fixed):
    h = np.full(len(xy), np.nan)
    eps = 1e-10 * np.ptp(xy, axis=0).max()
    for line, values in fixed:
        on = 0
        for k, node in enumerate(xy):
            p = Point(node)
            if line.distance(p) > eps:
                continue
            t = line.project(p, normalized=True)
            value = (1 - t) * values[0] + t * values[1]
            if np.isfinite(h[k]) and not np.isclose(h[k], value, rtol=1e-11, atol=1e-10):
                raise ValueError("Conflicting prescribed hydraulic heads")
            h[k] = value
            on += 1
        if on < 2:
            raise ValueError("A prescribed head segment has no resolved edge")
    return h


def _solve(xy, cells, conductivity, fixed):
    matrix, area, grads = _assemble(xy, cells, conductivity)
    h = _prescribed(xy, fixed)
    known = np.isfinite(h)
    count, groups = connected_components(matrix, directed=False)
    if len(np.unique(groups[known])) != count:
        raise ValueError("A prescribed head is required on every connected component")
    free = ~known
    if np.any(free):
        with warnings.catch_warnings():
            warnings.simplefilter("error", MatrixRankWarning)
            h[free] = spsolve(matrix[free][:, free], -matrix[free][:, known] @ h[known])
    if not np.isfinite(h).all():
        raise ValueError("Hydraulic solution is non-finite")
    residual = matrix @ h
    reference = np.max(abs(matrix) @ abs(h))
    tol = 1e-9 * max(reference, np.finfo(float).tiny)
    if np.max(abs(residual[free]), initial=0.) > tol or abs(residual[known].sum()) > tol * len(xy):
        raise ValueError("Hydraulic balance tolerance not met")
    gradient = np.einsum("ei,eij->ej", h[cells], grads)
    return h, area, gradient, dict(
        max_free_residual_m2_s=float(np.max(abs(residual[free]), initial=0.)),
        net_prescribed_reaction_m2_s=float(residual[known].sum()),
        inflow_m2_s=float(np.maximum(residual[known], 0.).sum()),
        outflow_m2_s=float(np.maximum(-residual[known], 0.).sum()),
        prescribed_nodes=int(known.sum()))


def _domain(model, settings):
    if model.get("dimension") != 2 or not model.get("regions"):
        raise ValueError("2D model with at least one finite polygon required")
    specs = model["regions"]
    names = [r["name"] for r in specs]
    if len(set(names)) != len(names) or set(settings["materials"]) != set(names):
        raise ValueError("Provide hydraulic properties for every unique region name")
    if any(i.get("contact", False) for i in model.get("interfaces", [])):
        raise ValueError("Seepage transfer requires bonded interfaces")
    if any(r["material"].get("model", "elastic") != "elastic" or
           r["material"].get("gamma", 0.) != 0 or "pore_pressure_affine" in r["material"] or
           "body_patches" in r for r in specs):
        raise ValueError("Start from elastic regions without competing body or pressure loads")
    props = [settings["materials"][name] for name in names]
    k = np.array([_number(p["conductivity_m_s"], "conductivity") for p in props])
    gamma = [_number(p["gamma_total_kN_m3"], "saturated unit weight") for p in props]
    gamma_w = _number(settings["gamma_water_kN_m3"], "water unit weight")
    max_area = _number(settings["max_area_m2"], "maximum triangle area")
    budget = settings.get("max_triangles", 2000)
    if isinstance(budget, bool) or not isinstance(budget, int) or budget <= 0:
        raise ValueError("Positive integer triangle budget required")
    domains = [_polygon(r, r.get("element_order", model.get("element_order", 2))) for r in specs]
    union = unary_union(domains)
    if not math.isclose(union.area, sum(p.area for p in domains), rel_tol=1e-10):
        raise ValueError("Mechanical regions must not overlap")
    _check_bonds(specs, domains, model.get("interfaces", []))
    if union.geom_type == "MultiPolygon":
        parts = list(union.geoms)
        if any(a.touches(b) for i, a in enumerate(parts) for b in parts[i+1:]):
            raise ValueError("Point-only hydraulic connections are unsupported")
    fixed = _boundaries(settings["prescribed_heads"], union.boundary)
    xy, cells, owner = _mesh(domains, fixed, max_area, budget)
    return names, k, gamma, gamma_w, fixed, xy, cells, owner, domains


def couple_seepage(model, settings):
    """Saturated steady flow, with head in metres and +Y elevation."""
    names, k, gamma, gamma_w, fixed, xy, cells, owner, domains = _domain(model, settings)
    head, area, gradient, balance = _solve(xy, cells, k[owner], fixed)
    coverage = np.bincount(owner, weights=area, minlength=len(domains))
    if not np.allclose(coverage, [p.area for p in domains], atol=0, rtol=1e-9):
        raise ValueError("Incomplete triangulation of hydraulic regions")
    return _transfer(model, settings, names, k, gamma, gamma_w, xy, cells, owner,
                     head, area, gradient, balance)


def _transfer(model, settings, names, k, gamma, gamma_w, xy, cells, owner,
              head, area, gradient, balance):
    coupled = deepcopy(model)
    specs = coupled["regions"]
    water = gamma_w * (head - xy[:, 1])
    if np.min(water) < -1e-7:
        raise ValueError("Negative pore pressure: a saturated solution cannot represent a free surface")
    pressure_gradient = gamma_w * (gradient - [0., 1.])
    for spec in specs:
        spec["body_patches"] = []
    for tri, rid, grad in zip(cells, owner, pressure_gradient):
        offset = water[tri[0]] - xy[tri[0]] @ grad
        specs[rid]["body_patches"].append(dict(
            polygon=xy[tri].tolist(), pressure=[float(offset), *grad.tolist()], gamma_total=gamma[rid]))
    report = dict(method="steady saturated P1 Darcy flow, one-way effective stress",
                  vertices_m=xy.tolist(), triangles=cells.tolist(), region=[names[i] for i in owner],
                  head_m=head.tolist(), pressure_kPa=water.tolist(), gradient=gradient.tolist(),
                  max_gradient=float(np.linalg.norm(gradient, axis=1).max()),
                  darcy_flux_m_s=(-k[owner, None] * gradient).tolist(), balance=balance,
                  max_triangle_area_m2=float(area.max()), settings=deepcopy(settings))
    return coupled, report

def transient_seepage(model, settings):
    """Saturated storage and endpoint heads on a fixed triangular grid.

    The initial state is steady for prescribed_heads. History entries specify
    later times with optionally changed values on the same exterior segments.
    Return the final effective-stress model and the complete hydraulic record.
    """
    from scipy.sparse import diags
    names, k, gamma, gamma_w, fixed, xy, cells, owner, domains = _domain(model, settings)
    history = settings.get("history")
    if not isinstance(history, list) or not history or len(history)*len(cells) > 2_000_000:
        raise ValueError("Provide a nonempty history within the two-million cell-step budget")
    storage = np.array([_number(settings["materials"][name].get("specific_storage_per_m"),
                                "specific storage") for name in names])
    matrix, area, grads = _assemble(xy, cells, k[owner])
    if not np.allclose(np.bincount(owner, weights=area, minlength=len(domains)),
                       [p.area for p in domains], atol=0, rtol=1e-9):
        raise ValueError("Incomplete triangle coverage")
    mass = np.bincount(cells.ravel(), weights=np.repeat(area*storage[owner]/3, 3), minlength=len(xy))
    h, _, gradient, balance = _solve(xy, cells, k[owner], fixed)
    known = np.isfinite(_prescribed(xy, fixed))
    free = ~known
    steps = []

    def snapshot(time):
        p = gamma_w*(h-xy[:, 1])
        if np.min(p) < -1e-7:
            raise ValueError("Negative pore pressure in saturated history; use a free-surface model")
        steps.append(dict(time_s=time, head_m=h.tolist(), pressure_kPa=p.tolist(), balance=balance,
                          gradient=gradient.tolist(), max_gradient=float(np.linalg.norm(gradient, axis=1).max()),
                          darcy_flux_m_s=(-k[owner, None]*gradient).tolist()))

    time = 0.
    snapshot(time)
    for item in history:
        end = _number(item["time_s"], "time")
        if end <= time or set(item)-{"time_s", "heads"}:
            raise ValueError("Provide strictly increasing time_s and optional heads")
        if "heads" in item:
            if not isinstance(item["heads"], list) or len(item["heads"]) != len(fixed):
                raise ValueError("One scalar or endpoint head pair per prescribed segment required")
            fixed = _boundaries([dict(segment=list(line.coords), head=value)
                                 for (line, _), value in zip(fixed, item["heads"])],
                                unary_union(domains).boundary)
        dt = end-time
        next_h = _prescribed(xy, fixed)
        lhs = matrix+diags(mass/dt)
        if np.any(free):
            rhs = mass[free]*h[free]/dt-lhs[free][:, known] @ next_h[known]
            with warnings.catch_warnings():
                warnings.simplefilter("error", MatrixRankWarning)
                next_h[free] = spsolve(lhs[free][:, free], rhs)
        rate = mass*(next_h-h)/dt
        residual = matrix @ next_h+rate
        scale = max(np.max(abs(matrix) @ abs(next_h)), np.max(abs(rate)), 1e-30)
        err = np.max(abs(residual[free]), initial=0.)
        mismatch = residual[known].sum()-rate.sum()
        if (not np.isfinite(next_h).all() or err > 1e-9*scale
                or abs(mismatch) > len(h)*1e-9*scale):
            raise ArithmeticError("Transient hydraulic balance tolerance not met")
        balance = dict(max_free_residual_m2_s=float(err), storage_rate_m2_s=float(rate.sum()),
                       inflow_m2_s=float(np.maximum(residual[known], 0.).sum()),
                       outflow_m2_s=float(np.maximum(-residual[known], 0.).sum()),
                       balance_error_m2_s=float(mismatch))
        h, time = next_h, end
        gradient = np.einsum("ei,eij->ej", h[cells], grads)
        snapshot(time)
    coupled, report = _transfer(model, settings, names, k, gamma, gamma_w, xy, cells, owner,
                                h, area, gradient, balance)
    report.update(method="transient saturated P1 Darcy, lumped storage, backward Euler; final BEM transfer",
                  steps=steps)
    return coupled, report
