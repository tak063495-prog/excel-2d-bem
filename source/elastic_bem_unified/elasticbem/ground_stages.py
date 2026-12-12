"""Drained horizontal deposits. Units m, kPa, kN/m³, compression positive.

The initial column is in equilibrium with zero displacement by definition.
Wide-area construction uses constrained vertical strain. Local strip loads
use a separate finite-domain plane-strain BEM increment on the intact profile.
"""
import math
import numpy as np
from .model import solve_model
from .precision import json_safe
from .slip_surface_dd.geometry import polygon_region


def _finite(value, what):
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value):
        raise ValueError(f"Finite numeric {what} required")
    return float(value)


def _profile(layers):
    if not layers or len(layers) > 100:
        raise ValueError("Specify 1..100 horizontal layers, top first")
    base = 0.
    result = []
    for i, spec in enumerate(layers):
        required = {"thickness", "gamma_t", "gamma_sat", "E", "nu", "K0"}
        if not required <= spec.keys() or set(spec)-required-{"name", "k", "Eur"}:
            raise ValueError("Check layer keys and required mechanical properties")
        row = {k: _finite(v, k) for k, v in spec.items() if k != "name"}
        if (min(row["thickness"], row["E"], row.get("Eur", 1), row.get("k", 1)) <= 0
                or not 0 <= row["nu"] < .5 or not 0 < row["gamma_t"] <= row["gamma_sat"]
                or row["K0"] < 0):
            raise ValueError("Invalid thickness, unit weights, stiffness, permeability or K0")
        nu = row["nu"]
        ratio = (1-nu)/((1+nu)*(1-2*nu))
        row.update(name=spec.get("name", f"layer_{i+1}"), top=base, base=base+row["thickness"],
                   M=row["E"]*ratio, Mur=row.get("Eur", row["E"])*ratio)
        base = row["base"]
        result.append(row)
    return result


def construction(layers, stages, water_depth=None, gamma_w=9.81):
    """Cumulative drained states, original depth datum and fixed base.

    Excavation monotonically removes original soil. Fill is an equivalent
    surface pressure, so the returned displacement is at its **base**.
    """
    profile = _profile(layers)
    base = profile[-1]["base"]
    gw = _finite(gamma_w, "gamma_w")
    if gw <= 0 or any(p["gamma_sat"] < gw for p in profile):
        raise ValueError("Check water and saturated unit weights")
    state = dict(excavation=0., fill_height=0., fill_gamma=0., surcharge=0.,
                 water_depth=base if water_depth is None else _finite(water_depth, "water_depth"))
    if state["water_depth"] < 0:
        raise ValueError("Ponding above the surface is not supported")
    steps = [dict(name="initial", **state)]
    if not isinstance(stages, list) or len(stages) > 100:
        raise ValueError("Specify a list of up to 100 construction stages")
    for step in stages:
        if not isinstance(step.get("name"), str) or not step["name"].strip() or set(step)-{"name"}-set(state):
            raise ValueError("Provide named stages and supported state variables")
        if any(s["name"] == step["name"] for s in steps):
            raise ValueError("Duplicate stage name")
        current = {k: _finite(step.get(k, v), k) for k, v in state.items()}
        if (not state["excavation"] <= current["excavation"] < base
                or current["water_depth"] < current["excavation"]
                or min(current.values()) < 0
                or (current["fill_height"] > 0 and current["fill_gamma"] <= 0)):
            raise ValueError("Check excavation sequence, water level, loads or fill weight")
        steps.append(dict(name=step["name"], **current))
        state = current

    # Split at all cuts and water tables so each sublayer has affine stress.
    levels = {0., *(r["base"] for r in profile)}
    levels.update(s[k] for s in steps for k in ("excavation", "water_depth") if s[k] < base)
    levels = sorted(levels)
    cells = []
    for a, b in zip(levels, levels[1:]):
        r = next(row for row in profile if row["base"] >= b)
        cells.append((a, b, r))

    def column(step):
        total = step["surcharge"] + step["fill_height"]*step["fill_gamma"]
        for a, b, layer in cells:
            if a < step["excavation"]:
                yield None
                continue
            gamma = layer["gamma_sat"] if a >= step["water_depth"] else layer["gamma_t"]
            bottom = total + gamma*(b-a)
            pore = gw*np.maximum(0., np.array([a, b])-step["water_depth"])
            yield np.array([total, bottom]), pore
            total = bottom

    cumulative = {a: 0. for a, _, _ in cells}
    history = []
    output = []
    for time, step in enumerate(steps):
        current = list(column(step))
        details = []
        for j, (a, b, layer) in enumerate(cells):
            if current[j] is None:
                continue
            total, pore = current[j]
            effective = total-pore
            if min(effective) < -1e-9:
                raise ValueError("Negative effective overburden in the retained ground")
            initial = history[0][j] if time else effective
            delta = effective-history[-1][j] if time else np.zeros(2)
            lateral = layer["K0"]*initial + layer["nu"]/(1-layer["nu"])*(effective-initial)
            # Above the previous peak use M, below it use Mur. Integrate
            # the positive part of the lower envelope of affine differences.
            breaks = [0., 1.]
            diffs = [effective-h[j] for h in history] if layer["M"] != layer["Mur"] else []
            for u, v in diffs:
                if u*v < 0:
                    breaks.append(u/(u-v))
            if diffs:
                # Intersections of previous stress profiles can also form
                # a breakpoint of the historical maximum.
                for k, f in enumerate(diffs):
                    for g in diffs[:k]:
                        u, v = f-g
                        if u*v < 0:
                            breaks.append(u/(u-v))
            breaks = np.unique(breaks)
            virgin = 0.
            if diffs:
                y = np.maximum(0., np.min([u+(v-u)*breaks for u, v in diffs], axis=0))
                virgin = np.sum(np.diff(breaks)*(y[1:]+y[:-1])/2)
            strain = delta.mean()/layer["Mur"]+virgin*(1/layer["M"]-1/layer["Mur"])
            details.append(dict(layer=layer["name"], depth_m=[a, b], total_vertical_kPa=total,
                                water_kPa=pore, effective_vertical_kPa=effective,
                                effective_horizontal_kPa=lateral, increment_m=strain*(b-a)))
        history.append([None if v is None else v[0]-v[1] for v in current])
        movement = 0.
        for cell in reversed(details):
            a = cell["depth_m"][0]
            cumulative[a] += cell["increment_m"]
            movement += cumulative[a]
            cell["movement_at_top_m"] = movement
        output.append(dict(state=step, profile=details,
                           surface_increment_m=sum(c["increment_m"] for c in details),
                           surface_movement_m=details[0]["movement_at_top_m"],
                           tension_warning=any(min(c["effective_horizontal_kPa"]) < -1e-9 for c in details)))
    return json_safe(dict(units="m, kPa; compression and downward movement positive",
                          assumption="drained constrained strain, fill as surcharge, fixed base",
                          layers=profile, stages=output))


def _strip_model(layers, width, spacing, strips, *, max_dof=3000):
    """Finite layered BEM with horizontal side rollers and a vertical base roller."""
    layers = _profile(layers)
    width, spacing = _finite(width, "width"), _finite(spacing, "spacing")
    if width <= 0 or spacing <= 0 or not strips or not 0 < max_dof <= 12000:
        raise ValueError("Positive width, spacing and bounded DOF budget with strips required")
    left, right = -width/2, width/2
    loads = []
    edge = {left, right}
    for load in strips:
        a, b, q = [_finite(load[k], k) for k in ("left", "right", "pressure")]
        if not left <= a < b <= right:
            raise ValueError("Loaded strip must lie on the surface")
        edge.update([a, b])
        loads.append((a, b, q))
    breaks = sorted(edge, reverse=True)
    n_top = sum(math.ceil((a-b)/spacing) for a, b in zip(breaks, breaks[1:]))
    count = 6*(n_top+(2*len(layers)-1)*math.ceil(width/spacing)
               +2*sum(math.ceil(r["thickness"]/spacing) for r in layers))
    if count > max_dof:
        raise ValueError(f"Boundary DOF budget exceeded ({count})")
    regions, interfaces, sides = [], [], []
    for i, r in enumerate(layers):
        y, z = -r["top"], -r["base"]
        xx = breaks if i == 0 else [right, left]
        points = [[left, z], [right, z], *[[x, y] for x in xx]]
        base = (["t", "u"], [0., 0.]) if i == len(layers)-1 else None
        wall = (["u", "t"], [0., 0.])
        top = [None] if i else [
            (["t", "t"], [0., -sum(q for a, b, q in loads if a <= lo and hi <= b)])
            for hi, lo in zip(xx, xx[1:])]
        region, groups = polygon_region(f"soil_{i+1}", points, [base, wall, *top, wall],
                                        dict(E=r["E"], nu=r["nu"]), spacing)
        if i:
            interfaces.append(dict(region_a=regions[-1]["name"], region_b=region["name"],
                                   elements_a=sides[-1][0], elements_b=groups[2][::-1]))
        regions.append(region)
        sides.append(groups)

    model = dict(dimension=2, state="plane_strain", regions=regions, interfaces=interfaces,
                 solver=dict(backend="dense"), linear_solver=dict(rtol=1e-10))
    return model, sides, loads


def strip_profile(layers, width, spacing, strips, *, max_dof=3000):
    """Incremental settlement and reaction for independent prescribed strip loads."""
    model, sides, loads = _strip_model(layers, width, spacing, strips, max_dof=max_dof)
    solved, disp, traction, info = solve_model(model)
    if not info["converged"]:
        raise ArithmeticError(info["error_code"])
    nodes = np.array([3*e+k for group in sides[0][2:-1] for e in group for k in range(3)])
    x = solved[0]["mesh"].x[nodes, 0]
    order = np.argsort(x)
    settlement = -disp[0][nodes, 1][order]
    mesh = solved[-1]["mesh"]
    reaction = 0.
    for e in sides[-1][0]:
        # Integral of the discontinuous quadratic basis on a straight panel.
        reaction += mesh.element_length[e]*np.dot([3/8, 1/4, 3/8], traction[-1][3*e:3*e+3, 1])
    load = sum((b-a)*q for a, b, q in loads)
    scale = sum((b-a)*abs(q) for a, b, q in loads)
    return json_safe(dict(assumption="increment only, finite plane strain, roller sides and base",
                          x_m=x[order], settlement_m=settlement, differential_m=np.ptp(settlement),
                          applied_kN_per_m=load, reaction_kN_per_m=reaction,
                          normalized_imbalance=abs(load-reaction)/max(scale, 1e-30), solver=info))

def halfplane_profile(E, nu, strips, x, reference_x):
    """Relative plane-strain surface movement under uniform normal strips.

    Integrate the logarithmic surface kernel exactly on each panel. A fixed
    datum cancels its dimensional logarithm and arbitrary rigid translation.
    """
    from scipy.special import xlogy
    E, nu = _finite(E, "E"), _finite(nu, "nu")
    datum = _finite(reference_x, "reference_x")
    x = np.asarray(x, float)
    if (x.ndim != 1 or len(x) == 0 or not np.isfinite(x).all() or not strips
            or E <= 0 or not -1 < nu < .5):
        raise ValueError("Finite surface stations, strip loads and elastic properties required")
    values = np.zeros_like(x)

    def integral(z):
        return z-xlogy(z, np.abs(z))

    for load in strips:
        a, b, q = [_finite(load[k], k) for k in ("left", "right", "pressure")]
        if not a < b:
            raise ValueError("Positive strip width required")
        values += q*(integral(x-a)-integral(x-b)-integral(datum-a)+integral(datum-b))
    values *= 2*(1-nu**2)/(math.pi*E)
    return json_safe(dict(x_m=x, reference_x_m=datum, relative_settlement_m=values,
                          differential_m=np.ptp(values), assumption="homogeneous elastic half-plane, relative to datum"))

def surface_flexibility(stations, layers, width, spacing, edges, *, max_dof=2000):
    """BEM contact compliance in interleaved (down, right) directions.

    Each force is uniform over a tributary strip. Return the work-conjugate
    panel average displacement. Reuse the same fixed operator for all loads.
    """
    from scipy.sparse.linalg import gmres
    from .model import BoundaryActions, build

    x = np.asarray(stations, float)
    edges = np.asarray(edges, float)
    n = len(x)
    if (not 1 <= n <= 80 or edges.shape != (n+1,) or not np.isfinite(edges).all()
            or not np.all(np.diff(edges) > 0) or not np.allclose(x, (edges[:-1]+edges[1:])/2,
                                                                   rtol=0, atol=1e-9)):
        raise ValueError("BEM contacts must be the ordered midpoints of 1..80 tributary strips")
    strips = [dict(left=a, right=b, pressure=0.) for a, b in zip(edges, edges[1:])]
    model, sides, _ = _strip_model(layers, width, spacing, strips, max_dof=max_dof)
    regions, pairs, paired = build(model)
    system = BoundaryActions(regions, pairs, paired)
    op = system.operator()
    pre = system.preconditioner()
    top = regions[0]["mesh"]
    panels = [e for group in sides[0][2:-1] for e in group]
    masks = []
    for a, b in zip(edges, edges[1:]):
        elements = [e for e in panels if a < top.x[3*e+1, 0] < b]
        idx = np.array([3*e+k for e in elements for k in range(3)], int)
        w = np.kron(top.element_length[elements]/(b-a), [3/8, 1/4, 3/8])
        if not np.isclose(w.sum(), 1., rtol=1e-10):
            raise ArithmeticError("Contact strip partition mismatch")
        masks.append((idx, w))
    basis = np.array([[0., -1.], [1., 0.]])
    C = np.zeros((2*n, 2*n))
    errors = []
    for j in range(2*n):
        t = [np.zeros_like(v) for v in system.t0]
        i = j//2
        t[0][masks[i][0]] = basis[j % 2]/(edges[i+1]-edges[i])
        rhs = -system.apply(system.u0, t)
        z, flag = gmres(op, rhs, M=pre, rtol=1e-10, restart=100, maxiter=100)
        err = np.linalg.norm(op@z-rhs)/max(np.linalg.norm(rhs), 1e-30)
        if flag or err > 2e-10:
            raise ArithmeticError("Contact BEM unit load did not converge")
        errors.append(err)
        u = system.decode(z)[0][0]
        for k, (idx, w) in enumerate(masks):
            C[2*k:2*k+2, j] = basis @ (w @ u[idx])
    mismatch = np.linalg.norm(C-C.T)/np.linalg.norm(C)
    if not np.isfinite(C).all() or np.linalg.eigvalsh((C+C.T)/2).min() <= 0:
        raise ArithmeticError("Elastic surface compliance must be positive definite")
    return C, dict(dof=system.n, max_unit_residual=max(errors), relative_reciprocity_defect=mismatch,
                   strip_widths_m=np.diff(edges))
