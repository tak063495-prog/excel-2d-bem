"""Independent static admissibility for a dry, straight, single-layer slope.

Piecewise affine stresses with continuous edge traction (Sloan, 1988,
https://doi.org/10.1002/nag.1610120105). No kinematic or plastic-flow
compatibility is imposed. In particular, this is NOT a validation of a BEM
displacement field or a collapse lower bound for non-associated flow.
"""
from collections import defaultdict
import math

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from shapely.geometry import Polygon

from exssas_ground import free_face_bounds


def _parameters(ground):
    if (len(ground["layers"]) != 1 or len(ground["ground"]) != 2 or ground["kh"] != 0
            or any(load["active"] for load in ground["loads"])):
        raise ValueError("Static check requires one straight layer without surcharge or seismic force")
    layer = ground["layers"][0]
    a, b = ground["ground"]
    poly = Polygon(layer["polygon"])
    left, bottom, right, _ = poly.bounds
    expect = Polygon([(left, bottom), (right, bottom), b, a])
    if (not poly.is_valid or not expect.is_valid or not poly.equals(expect)
            or left != a[0] or right != b[0] or min(a[1], b[1]) <= bottom
            or a[1] == b[1] or any(y > bottom for _, y in ground["water"])):
        raise ValueError("Static check requires a dry trapezoid with vertical sides and a flat base")
    gamma, phi = layer["gamma_t"], layer["phi"]
    if not (layer["cohesion"] == 0 and 0 < phi < 90 and math.isfinite(gamma) and gamma > 0):
        raise ValueError("Static check requires positive dry weight and friction with c = 0")
    bounds = free_face_bounds(ground)
    if len(bounds) != 1:
        raise ValueError("No unique analytical free-face upper limit")
    width = right-left
    return (np.array([left, bottom]), width, (a[1]-bottom)/width, (b[1]-bottom)/width,
            gamma, math.tan(math.radians(phi)), bounds[0]["static_fs_upper_limit"])


def _mesh(left_height, right_height, columns, refine):
    """Unit width. Each strip has one centre and four counterclockwise faces."""
    nodes, cells = [], []
    for i in range(columns+1):
        x = i/columns
        nodes.extend([(x, 0.), (x, (1-x)*left_height+x*right_height)])
    for i in range(columns):
        ring = [2*i, 2*i+2, 2*i+3, 2*i+1]
        centre = len(nodes)
        nodes.append(np.mean([nodes[j] for j in ring], axis=0))
        cells.extend((a, b, centre) for a, b in zip(ring, ring[1:]+ring[:1]))
    if refine:
        midpoints = {}

        def midpoint(i, j):
            edge = tuple(sorted((i, j)))
            if edge not in midpoints:
                midpoints[edge] = len(nodes)
                nodes.append(np.mean([nodes[i], nodes[j]], axis=0))
            return midpoints[edge]

        small = []
        for a, b, c in cells:
            i, j, k = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            small.extend(((a, i, k), (i, b, j), (k, j, c), (i, j, k)))
        cells = small
    return np.asarray(nodes), np.asarray(cells)


def _edges(nodes, cells):
    owners = defaultdict(list)
    for i, tri in enumerate(cells):
        for j, a in enumerate(tri):
            b = tri[(j+1) % 3]
            owners[tuple(sorted((a, b)))].append({a: 3*i+j, b: 3*i+(j+1) % 3})
    for (a, b), pair in owners.items():
        x, y = nodes[b]-nodes[a]
        normal = np.array([y, -x])/math.hypot(x, y)
        if len(pair) == 2:
            kind = "interior"
        elif nodes[a, 1] == nodes[b, 1] == 0.:
            kind = "base"
        elif nodes[a, 0] == nodes[b, 0]:
            kind = "roller"
        else:
            kind = "surface"
        for v in (a, b):
            yield kind, normal, [side[v] for side in pair]


def _field(nodes, cells, sine):
    """Compression positive. Normalize stress by gamma * width."""
    rows, cols, data, rhs = [], [], [], []
    size = 9*len(cells)

    def add(terms, value=0.):
        for j, coeff in terms:
            if coeff:
                rows.append(len(rhs))
                cols.append(j)
                data.append(coeff)
        rhs.append(value)

    for i, points in enumerate(nodes[cells]):
        gradients = np.linalg.inv(np.column_stack((points, np.ones(3))))[:2].T
        for k in (0, 1):
            add([(9*i+3*j+(k if axis == k else 2), gradients[j, axis])
                 for j in range(3) for axis in (0, 1)], -float(k))
    for kind, (nx, ny), indices in _edges(nodes, cells):
        i = 3*indices[0]
        if kind == "surface":
            # Zero traction and c=0 imply zero stress at a free surface.
            for k in range(3):
                add([(i+k, 1.)])
        elif kind == "roller":
            add([(i+2, 1.)])
        elif kind == "interior":
            j = 3*indices[1]
            add([(i, nx), (i+2, ny), (j, -nx), (j+2, -ny)])
            add([(i+2, nx), (i+1, ny), (j+2, -nx), (j+1, -ny)])
    eq = coo_matrix((data, (rows, cols)), shape=(len(rhs), size)).tocsr()

    # An inscribed polygon is conservative. No point is accepted on the
    # basis of this linearization alone. Recheck the exact cone below.
    from scipy.sparse import eye, kron
    facets = 64
    angles = 2*np.pi*np.arange(facets)/facets
    bound = sine*math.cos(math.pi/facets)
    cone = np.column_stack((np.cos(angles)-bound, -np.cos(angles)-bound, 2*np.sin(angles)))
    inequalities = kron(eye(size//3), cone, format="csr")
    result = linprog(np.tile([1., 1., 0.], size//3),
                     A_ub=inequalities, b_ub=np.zeros(inequalities.shape[0]),
                     A_eq=eq, b_eq=rhs, bounds=(None, None), method="highs",
                     options={"primal_feasibility_tolerance": 1e-9})
    if not result.success:
        return None
    return result.x.reshape(-1, 3, 3)


def audit_field(nodes, cells, stresses, sine):
    """Rebuild forces from edge fluxes and the exact MC cone at each vertex."""
    s = np.asarray(stresses, float)
    if s.shape != (len(cells), 3, 3) or not np.isfinite(s).all() or not 0 < sine < 1:
        raise ValueError("Invalid stress field or friction")
    xx, yy, xy = s.reshape(-1, 3).T
    tensors = np.stack((xx, xy, xy, yy), axis=1).reshape(-1, 2, 2)
    # zz may be chosen midway between in-plane principal stresses for the
    # static test. The largest and smallest principal stresses are in-plane.
    principal = np.linalg.eigvalsh(tensors)
    excess = principal[:, 1]-principal[:, 0]-sine*principal.sum(axis=1)
    balances = []
    for i, tri in enumerate(nodes[cells]):
        edge = np.roll(tri, -1, axis=0)-tri
        area = .5*np.linalg.det(np.stack((edge[0], edge[1])))
        if not area > 0:
            raise ValueError("Invalid stress triangle")
        normals = np.column_stack((edge[:, 1], -edge[:, 0]))
        v = tensors[3*i:3*i+3]
        force = np.einsum("kij,kj->i", (v+np.roll(v, -1, axis=0))*.5, normals)
        balances.append(np.linalg.norm(force/area+[0., 1.]))
    traction_error = 0.
    for kind, normal, indices in _edges(nodes, cells):
        tractions = tensors[indices] @ normal
        if kind == "base":
            continue
        if kind == "roller":
            error = abs(tractions[0, 1])
        elif kind == "surface":
            error = np.linalg.norm(tractions[0])
        else:
            error = np.linalg.norm(tractions[0]-tractions[1])
        traction_error = max(traction_error, error)
    errors = dict(relative_equilibrium_error=float(max(balances)),
                  normalized_traction_error=float(traction_error),
                  normalized_mc_excess=max(0., float(excess.max())))
    return dict(errors, passed=all(math.isfinite(e) and e <= 1e-8 for e in errors.values()))


def check_static(ground, tolerance=.005):
    """Return a separate numerical bracket for static stress feasibility only."""
    origin, width, h0, h1, gamma, friction, upper = _parameters(ground)
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Positive finite interval tolerance required")
    target = upper - min(tolerance/2, .0025, upper/2)
    if not 0 < target < upper:
        raise ValueError("Unrepresentable static test factor")
    sine = math.sin(math.atan(friction/target))
    result = dict(status="UNRESOLVED_STATIC_CHECK", source_sha256=ground["source"]["sha256"],
                  static_factor_interval=None, global_safety_factor=None,
                  trial_factor=target, free_face_upper=upper, friction_tangent=friction, partitions=[],
                  interpretation="Independent equilibrium and yield only. No BEM or non-associated collapse certification.")
    for columns in (2, 3):
        for fine in (False, True):
            nodes, cells = _mesh(h0, h1, columns, fine)
            s = _field(nodes, cells, sine)
            item = dict(columns=columns, subdivided=fine, triangles=len(cells), passed=False)
            result["partitions"].append(item)
            if s is None:
                item["reason"] = "No verified field from the inscribed cone LP. Not evidence of failure."
                continue
            item.update(audit_field(nodes, cells, s, sine))
            item.update(nodes_m=(origin+width*nodes).tolist(), connectivity=cells.tolist(),
                        compression_positive_xx_yy_xy_kPa=(s*(gamma*width)).tolist())
    if all(item["passed"] for item in result["partitions"]):
        result.update(status="STATIC_FIELDS_VERIFIED",
                      static_factor_interval=dict(feasible_trial=target, analytical_upper=upper,
                                                  width=upper-target))
    return result


def compare_peak(result, trial_factor, peak):
    """At a BEM peak, check all static stress limits on incident triangles.

    Compare at the actual BEM strength, never at a more favourable trial
    selected by the static solver. Do not feed these values back to the BEM.
    """
    if peak is None or result["static_factor_interval"] is None:
        return None
    if not math.isfinite(trial_factor) or not 0 < trial_factor <= result["trial_factor"]:
        return None
    point = np.asarray(peak["point"], float)
    sine = math.sin(math.atan(result["friction_tangent"]/trial_factor))
    limits = []
    for item in result["partitions"]:
        nodes = np.asarray(item["nodes_m"])
        cells = np.asarray(item["connectivity"])
        stress = np.asarray(item["compression_positive_xx_yy_xy_kPa"])
        found = False
        for i, (a, b, c) in enumerate(nodes[cells]):
            u, v = np.linalg.solve(np.column_stack((a-c, b-c)), point-c)
            weights = np.array([u, v, 1-u-v])
            if min(weights) < -1e-10:
                continue
            found = True
            xx, yy, xy = weights @ stress[i]
            excess = max(0., math.hypot(xx-yy, 2*xy)-sine*(xx+yy))
            limits.append(dict(triangles=len(cells), triangle=i,
                               compression_positive_xx_yy_xy_kPa=[xx, yy, xy],
                               yield_excess_kPa=excess))
        if not found:
            raise ValueError("Peak outside the static stress mesh")
    return dict(point=point.tolist(), factor=trial_factor, bem_yield_excess_kPa=peak["yield_excess_kPa"],
                independent_limits=limits)


def replay_static(ground, result):
    """Rebuild all four meshes from the workbook and check the saved fields."""
    origin, width, h0, h1, gamma, friction, upper = _parameters(ground)
    target = result["trial_factor"]
    if (result["source_sha256"] != ground["source"]["sha256"]
            or not 0 < target < upper or result["free_face_upper"] != upper
            or result["friction_tangent"] != friction
            or result.get("global_safety_factor") is not None
            or result["static_factor_interval"] != dict(feasible_trial=target,
                analytical_upper=upper, width=upper-target)):
        raise ValueError("Static report source or interval mismatch")
    required = [(2, False), (2, True), (3, False), (3, True)]
    if len(result["partitions"]) != len(required):
        raise ValueError("Incomplete static stress evidence")
    checks = []
    for item, (columns, fine) in zip(result["partitions"], required):
        nodes, cells = _mesh(h0, h1, columns, fine)
        if (item["columns"] != columns or item["subdivided"] is not fine
                or item["triangles"] != len(cells)
                or not np.array_equal(item["connectivity"], cells)
                or not np.array_equal(item["nodes_m"], origin+width*nodes)):
            raise ValueError("Static mesh mismatch")
        stresses = np.asarray(item["compression_positive_xx_yy_xy_kPa"], float)/(gamma*width)
        checks.append(audit_field(nodes, cells, stresses, math.sin(math.atan(friction/target))))
    if not all(c["passed"] for c in checks):
        raise ValueError("Saved static field violates equilibrium, tractions or yield")
    return checks


def main():
    import argparse
    import json
    from pathlib import Path
    from exssas_ground import read_ground

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="Write a new static report")
    group.add_argument("--verify", type=Path, help="Audit a saved report without rerunning the LP")
    parser.add_argument("--tolerance", type=float, default=.005)
    args = parser.parse_args()
    ground = read_ground(args.workbook)
    if args.verify:
        checks = replay_static(ground, json.loads(args.verify.read_text(encoding="utf-8")))
        print(json.dumps(checks, allow_nan=False))
    else:
        result = check_static(ground, args.tolerance)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, allow_nan=False, indent=2)
        print(result["status"], result["static_factor_interval"])


if __name__ == "__main__":
    main()
