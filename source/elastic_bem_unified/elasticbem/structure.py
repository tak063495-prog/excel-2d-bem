"""Elastic load combinations, uniform temperature and 2-D section cuts.

The effective elastic traction used for integration includes the constant
thermal eigenstress. Only physical boundary tractions are returned to users.
"""
from copy import deepcopy
import numpy as np
from .model import build, solve_model
from .precision import QuadraturePolicy, fields, json_safe


def equivalent(stress):
    """von Mises stress and maximum shear, using all three principal values."""
    s = np.asarray(stress, float)
    if (s.shape[-2:] != (3, 3) or not np.isfinite(s).all()
            or not np.allclose(s, s.swapaxes(-1, -2), atol=1e-8, rtol=1e-8)):
        raise ValueError("A finite symmetric 3x3 stress tensor is required")
    eig = np.linalg.eigvalsh(.5*(s+s.swapaxes(-1, -2)))
    vm = np.sqrt(1.5*np.sum((eig-eig.mean(axis=-1, keepdims=True))**2, axis=-1))
    return vm, .5*np.ptp(eig, axis=-1)


def _prepare(model, loads):
    """Scale only prescribed entries. A negative gravity factor reverses its direction."""
    model = deepcopy(model)
    regions, _, _ = build(model)
    d = model["dimension"]
    thermal = {}
    for region in regions:
        spec, mesh, mat = region["spec"], region["mesh"], region["mat"]
        material = spec["material"]
        if "gamma_total" in material or "pore_pressure_affine" in material:
            raise ValueError("Use the effective stress workflow for pore pressure")
        g = loads["gravity"]
        material["gamma"] = abs(g)*mat.gamma
        if g < 0:
            material["gravity_direction"] = (-np.asarray(mat.gravity_direction)).tolist()
        eps = loads["thermal_strain"]
        if eps and len(regions) != 1:
            raise ValueError("Uniform temperature currently requires one elastic region")
        ps = d == 2 and mat.state == "plane_stress"
        beta = mat.E*eps/(1-mat.nu if ps else 1-2*mat.nu)
        thermal[region["name"]] = np.diag([beta, beta, 0. if ps else beta])
        bcs = []
        for bc in spec["boundary_conditions"]:
            mask = np.asarray(bc["type"]) == "u"
            values = np.asarray(bc["values"])*np.where(mask, loads["displacement"], loads["traction"])
            if beta == 0:
                bcs.append(dict(bc, values=values.tolist()))
                continue
            for e in bc["elements"]:
                node = slice(e*mesh.nfield, (e+1)*mesh.nfield)
                v = values + np.where(mask, 0., beta*mesh.normal[node])
                bcs.append(dict(bc, elements=[e], values=v.tolist()))
        spec["boundary_conditions"] = bcs
    return model, thermal


def _section(cut, mesh, evaluate):
    """Integrate the right-face traction about the midpoint, with an order check."""
    from shapely.geometry import LineString
    ends = np.asarray([cut["start"], cut["end"]], float)
    n = cut.get("order", 6)
    if (mesh.dimension != 2 or ends.shape != (2, 2) or not np.isfinite(ends).all()
            or not isinstance(n, int) or not 2 <= n <= 64 or not all(mesh.planar)):
        raise ValueError("2D straight-edge region, two finite endpoints and order 2..64 required")
    length = np.linalg.norm(ends[1]-ends[0])
    if length <= 1e-12*mesh.scale:
        raise ValueError("Zero section length")
    segment = LineString(ends)
    if not mesh.inside(ends[0]) or any(segment.intersects(LineString(c[[0, -1]])) for c in mesh.curves):
        raise ValueError("Cut must stay strictly inside the region, excluding any openings")
    tangent = (ends[1]-ends[0])/length
    normal = np.array([tangent[1], -tangent[0]])

    def integrate(order):
        xi, w = np.polynomial.legendre.leggauss(order)
        off = xi[:, None]*tangent*length/2
        _, stress = evaluate(ends.mean(axis=0)+off)
        tr = stress[:, :2, :2] @ normal
        moment = off[:, 0]*tr[:, 1]-off[:, 1]*tr[:, 0]
        return (w*length/2) @ np.column_stack((tr @ normal, tr @ tangent, moment))

    coarse, fine = integrate(n), integrate(2*n)
    return dict(start=ends[0], end=ends[1], right_normal=normal, order=2*n,
                N_kN_per_m=fine[0], V_kN_per_m=fine[1], M_kNm_per_m=fine[2],
                absolute_order_difference_NVM=np.abs(fine-coarse))


def analyze(model, cases, combinations=None, sections=None):
    """Linear elastic cases and combinations evaluated before stress invariants.

    Each named case scales the base traction, prescribed displacement, gravity
    and uniform free strain (alpha * delta_T). Omitted components are zero.
    """
    if not isinstance(cases, dict) or not cases:
        raise ValueError("Named load cases required")
    keys = ("traction", "displacement", "gravity", "thermal_strain")
    vectors = {}
    for name, loads in cases.items():
        if not name or not isinstance(loads, dict) or set(loads)-set(keys):
            raise ValueError("Invalid load case or component")
        v = np.array([loads.get(k, 0.) for k in keys], float)
        if v.shape != (4,) or not np.isfinite(v).all():
            raise ValueError("Finite scalar load factors required")
        vectors[name] = v
    for name, factors in (combinations or {}).items():
        if (not name or name in vectors or not isinstance(factors, dict) or not factors
                or set(factors)-set(cases) or any(not np.isscalar(f) for f in factors.values())):
            raise ValueError("Specify a new combination of named basic cases only")
        v = sum(float(f)*vectors[k] for k, f in factors.items())
        if not np.isfinite(v).all():
            raise ValueError("Finite combination factors required")
        vectors[name] = v
    sections = sections or {}
    if set(sections)-{r["name"] for r in model["regions"]}:
        raise ValueError("Unknown section region")
    results = {}
    policy = QuadraturePolicy(**model.get("quadrature", {}))
    for name, vector in vectors.items():
        loads = dict(zip(keys, vector))
        current, thermal = _prepare(model, loads)
        regions, uu, tt, report = solve_model(current)
        if not report["converged"]:
            raise ArithmeticError(f"{name}: {report['error_code']}")
        results[name] = dict(loads=loads, solver=report, regions={})
        for r, u, t in zip(regions, uu, tt):
            key, mesh = r["name"], r["mesh"]
            eigen = thermal[key]

            def evaluate(points):
                disp, stress, checks = fields(points, mesh, r["mat"], u, t, policy)
                for check in checks:
                    if not check["converged"]:
                        raise ArithmeticError(f"{name}/{key}: {check['error_code']} at {check['point']}")
                return disp, stress-eigen

            out = dict(x_m=mesh.x, u_m=u, t_kPa=t-mesh.normal*eigen[0, 0])
            points = r["spec"].get("interior_points", [])
            if len(points):
                disp, stress = evaluate(points)
                vm, shear = equivalent(stress)
                out["interior"] = dict(x_m=points, u_m=disp, stress_kPa=stress,
                                       von_mises_kPa=vm, max_shear_kPa=shear)
            out["sections"] = [_section(s, mesh, evaluate) for s in sections.get(key, [])]
            results[name]["regions"][key] = out
    return json_safe(results)
