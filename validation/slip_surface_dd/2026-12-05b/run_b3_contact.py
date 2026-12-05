"""Item 3: force-resultant residual of the fixed-cut contact trial (V4/V5).

For each slope case the V1 cut (2026-12-05 v1.json, 0.5 m search) is held fixed at the
first V4 strength factor. Measured: uniform panel refinement, panel grading toward the
two cut ends, force quadrature order, nonlinear solver tolerance, a bonded (no-slip)
solve and the uncut single region with the same panels. Residual localisation: the
traction resultant of each boundary group (interface, exterior sides, panels near
cut ends) compared with the finest graded solution of the same case.
"""
import argparse
import json
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import HERE, PRIOR, write_json
from elasticbem.gravity import measure
from elasticbem.model import solve_model
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model, polygon_region
from elasticbem.slip_surface_dd.srm import force_balance
from run_v1 import MANIFEST, slope_model

SOURCE = json.loads((PRIOR / "v1.json").read_text())[-1]["cases"]
INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]
MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]


def law(index):
    case = MANIFEST["cases"][index]
    return Coulomb(case["c"], np.tan(np.deg2rad(case["phi_deg"])))


def group_forces(problem, result, ends, order=32):
    """Traction resultant per panel group; groups: interface, near cut ends (<1 m), rest."""
    out = {}
    for region, traction in zip(problem.regions, result.traction):
        mesh = region["mesh"]
        point, weight = mesh.regular_rule(order)
        basis = mesh.shape(point)
        for index, nodal in enumerate(traction.reshape(-1, mesh.nfield, 2)):
            y, jac, _ = mesh.geometry(index, point)
            force = (weight * jac) @ (basis @ nodal)
            centre = y.mean(axis=0)
            near = np.min(np.linalg.norm(ends - centre, axis=1)) < 1.0
            key = f"{region['name']}:{'near_end' if near else 'far'}"
            out[key] = out.get(key, np.zeros(2)) + force
        out[f"{region['name']}:body"] = measure(mesh) * region["mat"].body_force
    return out


def trial(index, spacing, *, end_spacing=None, grading=.5, order=32, xtol=1e-10, bonded=False,
          interface_spacing=None):
    line = np.asarray(SOURCE[index]["line_m"])
    timing = {}
    t0 = time.time()
    model = cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, spacing,
                      end_spacing=end_spacing, grading=grading, interface_spacing=interface_spacing)
    problem = ClosedInterface(model)
    timing["contact_operator_s"] = time.time() - t0
    t1 = time.time()
    applied = Coulomb(1e9, 0.) if bonded else law(index).reduced(INITIAL[index])
    result = problem.solve(applied, xtol=xtol)
    timing["contact_solve_s"] = time.time() - t1
    force = force_balance(problem, result, order=order)
    panels = sum(region["mesh"].ne for region in problem.regions)
    return dict(id=MANIFEST["cases"][index]["id"], spacing_m=spacing, end_spacing_m=end_spacing,
                interface_spacing_m=interface_spacing,
                grading=grading, force_order=order, xtol=xtol, bonded=bonded, panels=panels,
                interface_nodes=problem.count, factor=INITIAL[index],
                upper_rel=force[0]["relative_error"], lower_rel=force[1]["relative_error"],
                whole_rel=force[2]["relative_error"],
                max_rel=max(row["relative_error"] for row in force),
                residual_upper_kN_m=force[0]["residual_force"], residual_lower_kN_m=force[1]["residual_force"],
                residual_whole_kN_m=force[2]["residual_force"],
                contact=result.report, sliding_nodes=int(np.count_nonzero(result.sliding)),
                timing=timing,
                groups={k: v for k, v in group_forces(problem, result, line[[0, -1]]).items()}), problem, result


def uncut(spacing):
    t0 = time.time()
    model = slope_model(spacing)
    regions, u, t, report = solve_model(model)

    class P:
        pass
    p, r = P(), P()
    p.regions, r.traction = regions, t
    force = force_balance(p, r)
    return dict(spacing_m=spacing, rel=force[0]["relative_error"], residual_kN_m=force[0]["residual_force"],
                solve_s=time.time() - t0)


def run(cases, quick, extra=False):
    path = HERE / "b3-contact-residual.json"
    data = json.loads(path.read_text()) if path.exists() else dict(rows=[], uncut=[])
    done = {(r["id"], r["spacing_m"], r["end_spacing_m"], r["force_order"], r["xtol"], r["bonded"],
             r.get("interface_spacing_m")) for r in data["rows"]}

    def record(index, spacing, **kw):
        key = (MANIFEST["cases"][index]["id"], spacing, kw.get("end_spacing"), kw.get("order", 32),
               kw.get("xtol", 1e-10), kw.get("bonded", False), kw.get("interface_spacing"))
        if key in done:
            return
        row, _, _ = trial(index, spacing, **kw)
        data["rows"].append(row)
        done.add(key)
        print(f"{row['id']} h={spacing} end={row['end_spacing_m']} iface={row['interface_spacing_m']} order={row['force_order']} xtol={row['xtol']} "
              f"bonded={row['bonded']} panels={row['panels']} max_rel={row['max_rel']:.3e} "
              f"(upper {row['upper_rel']:.2e}, lower {row['lower_rel']:.2e}, whole {row['whole_rel']:.2e}) "
              f"slide={row['sliding_nodes']} conv={row['contact']['converged']} "
              f"t={sum(row['timing'].values()):.0f}s", flush=True)
        write_json("b3-contact-residual.json", data)

    if extra:
        for index in cases:
            record(index, .5, end_spacing=.0625, interface_spacing=.25)
            record(index, .5, end_spacing=.0625, interface_spacing=.125)
        return
    for spacing in (1., .5, .25):
        if spacing not in [u["spacing_m"] for u in data["uncut"]]:
            data["uncut"].append(uncut(spacing))
            print("uncut", data["uncut"][-1]["spacing_m"], f"{data['uncut'][-1]['rel']:.3e}", flush=True)
            write_json("b3-contact-residual.json", data)
    for index in cases:
        for spacing in (1., .5, .25):
            record(index, spacing)
        record(index, 1., bonded=True)
        record(index, .5, bonded=True)
        for end in (.25, .125, .0625):
            record(index, .5, end_spacing=end)
        if not quick:
            record(index, .25, end_spacing=.03125)
    index = 2
    for order in (8, 16, 64):
        record(index, 1., order=order)
    for xtol in (1e-6, 1e-8, 1e-12):
        record(index, .5, xtol=xtol)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", default="0,1,2,3")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--extra", action="store_true", help="interface-refined trials")
    args = parser.parse_args()
    with threadpool_limits(limits=int(__import__("os").environ.get("BLAS_THREADS", "4"))):
        run([int(c) for c in args.cases.split(",")], args.quick, args.extra)
