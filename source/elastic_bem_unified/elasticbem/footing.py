"""Plane-strain BEM for both the footing body and all soil layers.

The load is prescribed on the top of a solid footing. Only boundaries and
material interfaces are meshed. Coordinates use Y up, compressive pressure
and reported settlement are positive. Dry contact is initially coincident.
"""
import numpy as np
from .ground_stages import _strip_model, _finite
from .model import solve_model
from .precision import fields, json_safe
from .slip_surface_dd.geometry import polygon_region
from .slip_surface_dd.contact import ClosedInterface, Coulomb
from .slip_surface_dd.opening import OpeningInterface


def footing_model(layers, width, spacing, edges, pressure, height, E, nu, shear=None,
                  max_dof=1800):
    edges = np.asarray(edges, float)
    q = np.asarray(pressure, float)
    shear = np.zeros_like(q) if shear is None else np.asarray(shear, float)
    if (edges.ndim != 1 or len(edges) < 2 or not np.all(np.diff(edges) > 0)
            or q.shape != (len(edges)-1,) or shear.shape != q.shape
            or not all(np.isfinite(a).all() for a in [edges, q, shear])):
        raise ValueError("One pressure and shear per ordered interval required")
    h, modulus, ratio = [_finite(v, k) for v, k in ((height, "height"), (E, "E"), (nu, "nu"))]
    if h <= 0 or modulus <= 0 or not -1 < ratio < .5 or not 0 < max_dof <= 4000:
        raise ValueError("Check footing thickness, elastic constants and unknown budget")
    strips = [dict(left=a, right=b, pressure=0.) for a, b in zip(edges, edges[1:])]
    model, sides, _ = _strip_model(layers, width, spacing, strips, max_dof=max_dof)
    if edges[0] <= -width/2 or edges[-1] >= width/2:
        raise ValueError("Leave soil on both sides of the footing")
    ground = model["regions"][0]
    # The side groups span bottom, right, exposed surface, loaded panels,
    # exposed surface, left. Remove the prescribed BC only where bonded.
    top = [e for group in sides[0][3:-2] for e in group]
    selected = set(top)
    ground["boundary_conditions"] = [bc for bc in ground["boundary_conditions"]
                                      if selected.isdisjoint(bc["elements"])]
    estimated = 6*(sum(len(r["elements"]) for r in model["regions"])
                   + 2*(len(top)+int(np.ceil(h/spacing))))
    if estimated > max_dof:
        raise ValueError(f"Solid footing boundary DOF budget exceeded ({estimated})")
    polygon = [[x, 0.] for x in edges]+[[x, h] for x in edges[::-1]]
    free = (["t", "t"], [0., 0.])
    loads = [(["t", "t"], [t, -p]) for t, p in zip(shear[::-1], q[::-1])]
    block, groups = polygon_region("footing", polygon, [None]*len(q)+[free, *loads, free],
                                   dict(E=modulus, nu=ratio), spacing)
    base = [e for side in groups[:len(q)] for e in side]
    if len(base) != len(top):
        raise ValueError("Footing and soil contact meshes do not match")
    model["equilibrium_compatibility"] = True
    model["regions"].append(block)
    model["interfaces"].append(dict(region_a="footing", region_b=ground["name"],
                                    elements_a=base, elements_b=top[::-1], contact=True))
    return model


def solve_footing(*, interface="bonded", mu=None, points=None, **inputs):
    """Complete bonding or a monotone Coulomb step on the dry footing base."""
    model = footing_model(**inputs)
    if interface == "bonded" and mu is None:
        regions, u, t, report = solve_model(model)
        if not report["converged"]:
            raise ArithmeticError(report["error_code"])
        from .equilibrium import raw_defects
        report["equilibrium_compatibility"] = raw_defects(regions, u, t)
        gaps = slips = None
    elif interface == "coulomb" and mu is not None:
        if _finite(mu, "friction") <= 0:
            raise ValueError("Positive friction required to restrain a floating footing")
        widths = np.diff(inputs["edges"])
        vertical = widths @ inputs["pressure"]
        horizontal = 0. if inputs.get("shear") is None else widths @ inputs["shear"]
        if vertical <= 0 or abs(horizontal) >= mu*vertical:
            raise ValueError("Dry floating footing needs compression with spare friction capacity")
        contact = ClosedInterface(model, backend="dense")
        problem = OpeningInterface(contact)
        law = Coulomb(0., mu)
        zero = np.zeros(contact.count)
        pivot = problem.pivot_solve(law, zero, zero, 1.)
        if pivot is None:
            raise ArithmeticError("No certified contact solution: "+str(problem.pivot_info))
        result, gaps = problem.finish(law, zero, zero, pivot[0], 1.,
                                      iterations=problem.pivot_info["iterations"])
        regions, u, t = contact.regions, result.displacement, result.traction
        report, slips = result.report, result.jump
        report["message"] = "Coulomb active-set pivot"
        if not report["converged"] or not all(np.isfinite(v).all() for v in [*u, *t]):
            raise ArithmeticError("Contact equilibrium or compatibility failed")
    else:
        raise ValueError("Use bonded without mu or coulomb with a positive mu")

    base = model["interfaces"][-1]["elements_a"]
    mesh = regions[-1]["mesh"]
    idx = np.array([3*e+k for e in base for k in range(3)])
    lengths = mesh.element_length[base]
    weights = np.kron(lengths, [3/8, 1/4, 3/8])
    x = mesh.x[idx, 0]
    compression = t[-1][idx, 1]
    movement = -u[-1][idx, 1]
    widths = np.diff(inputs["edges"])
    applied = widths @ inputs["pressure"]
    scale = widths @ np.abs(inputs["pressure"])
    reaction = weights @ compression
    top_shear = np.asarray(inputs.get("shear") if inputs.get("shear") is not None
                           else np.zeros_like(widths))
    shear_error = weights @ t[-1][idx, 0] + widths @ top_shear
    centroid = (np.asarray(inputs["edges"][:-1])+inputs["edges"][1:])/2
    # Integrate x*t using the same discontinuous quadratic interpolant.
    lever = mesh.x[np.array(base)*3+1, 0]
    moment = np.dot(lengths, compression.reshape(-1, 3) @ np.array([3/8, 1/4, 3/8]) * lever)
    moment += np.dot(lengths**2, (compression[2::3]-compression[::3])/8)
    moment -= widths @ (inputs["pressure"]*centroid+inputs["height"]*top_shear)
    force_scale = max(scale, widths @ np.abs(top_shear), 1.)
    if (max(abs(shear_error), abs(reaction-applied)) > 1e-6*force_scale
            or abs(moment) > 1e-6*force_scale*max(widths.sum(), inputs["height"])):
        raise ArithmeticError("Independent force or moment balance failed")
    station = dict(x_m=x, settlement_m=movement, pressure_kPa=compression,
                   shear_on_footing_kPa=t[-1][idx, 0])
    if gaps is not None:
        station.update(opening_m=gaps, slip_m=slips)
    records = {}
    points = points or {}
    if set(points)-{r["name"] for r in regions}:
        raise ValueError("Unknown interior sampling region")
    for r, uu, tt in zip(regions, u, t):
        key = r["name"]
        if key in points:
            disp, stress, checks = fields(points[key], r["mesh"], r["mat"], uu, tt)
            if not checks or any(not item["converged"] for item in checks):
                raise ArithmeticError(f"Interior field not qualified for {key}")
            records[key] = dict(xy_m=points[key], u_m=disp, stress_kPa=stress)
    return json_safe(dict(method="BEM-BEM", interface=interface, solver=report,
                          boundary_dof=sum(a.size for a in u), base=station, interior=records,
                          bonded_tension_warning=interface == "bonded" and bool(min(compression) < -1e-6),
                          applied_kN_per_m=applied, reaction_kN_per_m=reaction,
                          normalized_imbalance=abs(reaction-applied)/max(scale, 1e-30),
                          shear_imbalance_kN_per_m=shear_error, moment_imbalance_kNm_per_m=moment,
                          mean_settlement_m=weights @ movement/widths.sum(),
                          differential_m=np.ptp(movement)))

def compare_footing(**inputs):
    """Compare a solid BEM footing with an equivalent unit-width frame.

    Same applied vertical resultant and centroid. Contact on the frame is
    lumped at strip centres and axial rotations act at the centreline.
    """
    from .frame_contact import solve_frame
    if (inputs.get("interface") != "coulomb" or inputs.get("mu", 0) <= 0
            or np.any(inputs.get("shear", 0)) or len(inputs["edges"]) < 3):
        raise ValueError("Comparison requires Coulomb contact and vertical loads on at least two panels")
    solid = solve_footing(**inputs)
    edges = np.asarray(inputs["edges"], float)
    centers, widths = (edges[1:]+edges[:-1])/2, np.diff(edges)
    h = inputs["height"]
    E = inputs["E"]/(1-inputs["nu"]**2)
    soil = {k: inputs[k] for k in ("layers", "width", "spacing", "edges")}
    frame = solve_frame(nodes=[[x, 0.] for x in centers],
                        elements=[dict(a=i, b=i+1, EA=E*h, EI=E*h**3/12) for i in range(len(centers)-1)],
                        loads=[dict(node=i, Fy=float(p*w)) for i, (p, w) in enumerate(zip(inputs["pressure"], widths))],
                        contacts=[dict(node=i, mu=inputs["mu"]) for i in range(len(centers))],
                        soil=soil)
    movement = np.asarray(frame["displacements_m_rad"])[:, 1]
    mean = widths @ movement/widths.sum()
    return json_safe(dict(solid=solid, frame=frame, frame_mean_settlement_m=mean,
                          difference_frame_minus_solid_m=mean-solid["mean_settlement_m"],
                          frame_ground_force_kN_per_m=sum(c["normal_kN"] for c in frame["contacts"])))
