"""Independent static limit equilibrium screening on explicit trial surfaces.

Bishop simplified is used on circular arcs, Janbu simplified (no correction
factor) on noncircular paths. Both retain the sign of every slice inclination.
Their minima are reported separately from the BEM strength-reduction result.
"""
import math
import numpy as np
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union
from exssas_ground import partition, water_level


def slice_factor(slices, method, *, tolerance=1e-9, limit=150):
    """Use total slice weight and effective Mohr-Coulomb strength."""
    if method not in ("bishop", "janbu"):
        raise ValueError("Expected bishop or janbu")
    if not slices or not math.isfinite(tolerance) or tolerance <= 0 or limit < 1:
        raise ValueError("Slice data and positive iteration controls required")
    W, b, angle, c, phi, u = np.array([[s[key] for s in slices] for key in
                                       ("weight", "width", "angle", "cohesion", "phi", "water")], float)
    if (not np.isfinite([W, b, angle, c, phi, u]).all() or min(W) <= 0 or min(b) <= 0
            or min(c) < 0 or min(u) < 0 or min(phi) < 0 or max(phi) >= 90
            or max(abs(angle)) >= np.pi/2):
        raise ValueError("Invalid slice geometry, loads or strength")
    cp, sn, tf = np.cos(angle), np.sin(angle), np.tan(np.radians(phi))
    scale = np.ones_like(b) if method == "bishop" else 1/cp
    driving = (W*sn*scale).sum()
    if driving <= 1e-10*W.sum():
        raise ValueError("Nonpositive gravitational driving action")
    available = c*b+(W-u*b)*tf
    fs = max(1., float(available.sum()/driving))
    for iteration in range(1, limit+1):
        denominator = cp+sn*tf/fs
        if min(denominator) < .2:
            raise ValueError("Singular or poorly conditioned slice equilibrium")
        next_fs = float((available*scale/denominator).sum()/driving)
        if not np.isfinite(next_fs) or next_fs <= 0:
            raise ValueError("No positive slice-equilibrium factor")
        if abs(next_fs-fs) < tolerance*max(1., fs):
            # Effective normal resultant from vertical equilibrium. A tensile
            # base needs a different contact/tension-crack assumption.
            effective = (W-u*b-c*b*sn/(cp*next_fs))/denominator
            if min(effective) < -1e-8*max(W):
                raise ValueError("Tension under a slice base")
            return dict(method=method, factor=next_fs, iterations=iteration,
                        minimum_effective_normal_kN_m=float(min(effective)),
                        residual=abs(next_fs-fs))
        fs = next_fs
    raise ValueError("Slice equilibrium did not converge")


def _intersection_x(shape):
    if shape.is_empty:
        return []
    if shape.geom_type == "Point":
        return [shape.x]
    if hasattr(shape, "geoms"):
        return [x for g in shape.geoms for x in _intersection_x(g)]
    raise ValueError("Trial base overlaps a material boundary")


def _arc(ground, circle, spacing):
    """Intersect the lower semicircle with every straight ground segment."""
    cx, cy, radius = np.asarray(circle, float)
    if not np.isfinite([cx, cy, radius]).all() or radius <= 0:
        raise ValueError("Positive circle radius and finite centre required")
    roots = []
    for a, b in zip(ground, ground[1:]):
        v = b-a
        origin = a-[cx, cy]
        mid = -(origin @ v)/(v @ v)
        rem = radius**2-np.sum((origin+mid*v)**2)
        if rem <= 0:
            continue
        d = math.sqrt(rem/(v @ v))
        for t in [mid-d, mid+d]:
            x, y = a+t*v
            if -1e-10 <= t <= 1+1e-10 and y < cy-1e-8*radius:
                roots.append(float(x))
    roots = sorted(roots)
    roots = [x for i, x in enumerate(roots) if i == 0 or x-roots[i-1] > 1e-9*radius]
    if len(roots) != 2 or roots[1]-roots[0] <= 1e-8*radius:
        raise ValueError("Expected two distinct lower-arc daylight points")
    count = max(8, math.ceil((roots[1]-roots[0])/spacing))
    if count > 2000:
        raise ValueError("Slice budget exceeded")
    x = np.linspace(*roots, count+1)
    return np.column_stack((x, cy-np.sqrt(np.maximum(0., radius**2-(x-cx)**2))))


def _setting(ground):
    if ground.get("kh", 0.) != 0 or ground.get("case", "STATIC") != "STATIC":
        raise ValueError("Static load cases only")
    top = np.asarray(ground["ground"], float)
    if (len(top) < 2 or top.ndim != 2 or top.shape[1] != 2 or not np.isfinite(top).all()
            or min(np.diff(top[:, 0])) <= 0):
        raise ValueError("Slice search requires a single-valued ground elevation")
    parts = [(Polygon(p["polygon"]), p["gamma"]) for p in partition(ground)]
    layers = [(Polygon(p["polygon"]), p) for p in ground["layers"]]
    domain = unary_union([p for p, _ in layers])
    return top, parts, layers, domain

def _slices(ground, setup, trial, spacing):
    top, parts, layers, domain = setup
    if set(trial) == {"circle"}:
        points = _arc(top, trial["circle"], spacing)
        method = "bishop"
    elif set(trial) == {"path"}:
        points = np.asarray(trial["path"], float)
        method = "janbu"
    else:
        raise ValueError("Provide exactly one circle or one path")
    if (points.ndim != 2 or points.shape[1] != 2 or not 2 <= len(points) <= 2001
            or not np.isfinite(points).all() or min(np.diff(points[:, 0])) <= 0):
        raise ValueError("Provide a finite left-to-right single-valued slip path")
    left, right = points[0, 0], points[-1, 0]
    surface = lambda x: np.interp(x, top[:, 0], top[:, 1])
    base = lambda x: np.interp(x, points[:, 0], points[:, 1])
    tol = 1e-8*max(1., right-left)
    if (left < top[0, 0]-tol or right > top[-1, 0]+tol
            or max(abs(points[[0, -1], 1]-surface([left, right]))) > tol):
        raise ValueError("Trial endpoints must be on the surface")
    # Snap daylight ordinates within the accepted tolerance. A tiny overshoot
    # would otherwise turn the triangular end slice into a self-intersection.
    points = points.copy()
    points[[0, -1], 1] = surface([left, right])
    line = LineString(points)
    search = ground.get("search", {})
    for x1, y1, x2, y2 in search.get("never_cut", []):
        if line.intersects(LineString([(x1, y1), (x2, y2)])):
            raise ValueError("Trial crosses an excluded segment")
    drop = points[0, 1]-points[-1, 1]
    sign = -1 if drop < -tol else 1
    controls = [*points[:, 0], *top[:, 0], *[p[0] for p in ground.get("water", [])]]
    for patch in ground["loads"]:
        if patch["active"]:
            if patch["q"] < 0:
                raise ValueError("Only downward surcharge is supported")
            controls.extend([patch["x1"], patch["x2"]])
    for shape, _ in layers:
        controls.extend(_intersection_x(shape.boundary.intersection(line)))
    count = math.ceil((right-left)/spacing)
    if count > 2000:
        raise ValueError("Slice budget exceeded")
    controls.extend(np.linspace(left, right, max(count, 2)+1))
    edges = [left]
    for x in sorted(controls):
        if edges[-1]+tol < x < right-tol:
            edges.append(x)
    edges.append(right)
    if len(edges) > 2501:
        raise ValueError("Slice budget exceeded")
    depths = surface(edges)-base(edges)
    if min(depths[1:-1]) <= tol or max(depths) < search.get("min_slip_depth", 0):
        raise ValueError("Insufficient depth or intermediate daylight point")
    slices = []
    for a, b in zip(edges, edges[1:]):
        mid = (a+b)/2
        tile = Polygon([(a, base(a)), (b, base(b)), (b, surface(b)), (a, surface(a))])
        if not tile.is_valid or tile.area <= 0 or tile.difference(domain).area > 1.e-8*tile.area+tol**2:
            raise ValueError("Slip mass extends beyond the soil model")
        weight = sum(tile.intersection(shape).area*g for shape, g in parts)
        weight += (b-a)*sum(q["q"] for q in ground["loads"] if q["active"] and q["x1"] <= mid < q["x2"])
        soil = [props for shape, props in layers if shape.contains(Point(mid, base(mid)))]
        if len(soil) != 1:
            raise ValueError("Ambiguous strength at the trial base")
        level = water_level(ground, mid) if ground["water"] else None
        water = 0.
        if level is not None:
            # Linear traces can be wet over just part of the slice. Integrate
            # their positive difference exactly, including partial wetting.
            p = next(((u, v) for u, v in zip(ground["water"], ground["water"][1:])
                      if u[0] <= mid < v[0]), None)
            if p is None:
                raise ValueError("Invalid water segment")
            u, v = p
            water_y = lambda x: u[1]+(x-u[0])*(v[1]-u[1])/(v[0]-u[0])
            if max(water_y(a)-surface(a), water_y(b)-surface(b)) > tol:
                raise ValueError("Ponded surface water requires an external pressure model")
            h0, h1 = water_y(a)-base(a), water_y(b)-base(b)
            wet = (max(0., h0)+max(0., h1))/2
            if h0*h1 < 0:
                wet *= max(h0, h1)/abs(h1-h0)
            water = ground["gamma_water"]*wet
        angle = math.atan2(sign*(base(a)-base(b)), b-a)
        slices.append(dict(x=mid, width=b-a, weight=weight, angle=angle, water=water,
                           cohesion=soil[0]["cohesion"], phi=soil[0]["phi"], layer=soil[0]["id"]))
    if abs(drop) <= tol:
        # With level daylight points the load distribution determines the
        # driving direction. Reversal negates the driving term exactly.
        # Orient every base before evaluating denominators and reactions.
        component = math.sin if method == "bishop" else math.tan
        if math.fsum(s["weight"]*component(s["angle"]) for s in slices) < 0:
            for s in slices:
                s["angle"] = -s["angle"]
    return method, points, slices

def candidates(circles=(), paths=(), grid=None, path_families=(), budget=500):
    """Explicit circles or Cartesian centres/radii; vertex ordinates vary independently."""
    from itertools import product
    if type(budget) is not int or not 1 <= budget <= 5000:
        raise ValueError("Set a candidate budget in 1..5000")
    result = []

    def add(data):
        if len(result) >= budget:
            raise ValueError("Candidate budget exceeded")
        result.append(data)

    for circle in circles:
        add(dict(circle=circle))
    if grid is not None:
        if set(grid) != {"x", "y", "radius"}:
            raise ValueError("Grid needs x, y and radius arrays")
        for circle in product(grid["x"], grid["y"], grid["radius"]):
            add(dict(circle=list(circle)))
    for path in paths:
        add(dict(path=path))
    for family in path_families:
        if len(family["x"]) != len(family["y_options"]) or len(family["x"]) > 100:
            raise ValueError("One set of ordinates per path vertex required")
        for path in product(*family["y_options"]):
            add(dict(path=[[x, y] for x, y in zip(family["x"], path)]))
    if not result:
        raise ValueError("No trial surfaces specified")
    return result


def search(ground, spacing, **definition):
    if not math.isfinite(spacing) or spacing <= 0:
        raise ValueError("Positive slice width required")
    setup = _setting(ground)
    spacing = min(spacing, ground.get("search", {}).get("max_slice_width", spacing))
    best, rejected, records = {}, [], []
    for index, trial in enumerate(candidates(**definition)):
        try:
            kind, pts, slices = _slices(ground, setup, trial, spacing)
            result = slice_factor(slices, kind)
            result.update(candidate=index, trial=trial, slices=len(slices))
            records.append(result)
            if kind not in best or result["factor"] < best[kind]["factor"]:
                best[kind] = dict(result, points=pts.tolist(), slice_data=slices)
        except ValueError as error:
            rejected.append(dict(candidate=index, trial=trial, reason=str(error)))
    return dict(best_by_method=best, accepted=records, rejected=rejected,
                status="SAMPLED_SURFACES" if best else "NO_ADMISSIBLE_SURFACE",
                interpretation="Sampled static limit equilibrium screens only; no global bound or BEM certification.")

def sensitivity(ground, definition, *, samples, seed, cohesion_scale=(1., 1.),
                phi_delta_deg=(0., 0.), water_delta_m=(0., 0.)):
    """Repeat the search with bounded uniform Latin-hypercube scenarios."""
    from copy import deepcopy
    from scipy.stats import qmc
    params = dict(definition)
    params.pop("spacing")
    size = len(candidates(**params))
    bounds = np.asarray([cohesion_scale, phi_delta_deg, water_delta_m], float)
    if (type(samples) is not int or not 2 <= samples <= 1000 or type(seed) is not int
            or seed < 0 or samples*size > 10000 or bounds.shape != (3, 2)
            or not np.isfinite(bounds).all() or (bounds[:, 0] > bounds[:, 1]).any()
            or bounds[0, 0] < 0):
        raise ValueError("Invalid bounds, seed or sensitivity study budget")
    rows = []
    draws = qmc.LatinHypercube(3, seed=seed).random(samples)
    for scale, delta, rise in bounds[:, 0]+draws*(bounds[:, 1]-bounds[:, 0]):
        model = deepcopy(ground)
        for layer in model["layers"]:
            layer["cohesion"] *= float(scale)
            layer["phi"] += float(delta)
            if not 0 <= layer["phi"] < 90:
                raise ValueError("Friction angle outside physical range")
        model["water"] = [[x, y+float(rise)] for x, y in model["water"]]
        result = search(model, **definition)
        rows.append(dict(cohesion_scale=scale, phi_delta_deg=delta, water_delta_m=rise,
                         minima={key: value["factor"] for key, value in result["best_by_method"].items()},
                         rejected=len(result["rejected"])))
    summary = {}
    for key in ("bishop", "janbu"):
        values = [row["minima"][key] for row in rows if key in row["minima"]]
        if values:
            summary[key] = dict(admissible=len(values), missing=samples-len(values),
                                p05_p50_p95=np.quantile(values, [.05, .5, .95]).tolist(),
                                below_one=sum(v < 1. for v in values))
    return dict(seed=seed, scenarios=rows, summary=summary,
                interpretation="Sensitivity to assumed uniform ranges. Counts are not site failure probabilities.")
