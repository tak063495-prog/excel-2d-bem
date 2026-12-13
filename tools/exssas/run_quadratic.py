"""Re-solve a saved dry EXSSAS trial with quadratic BEM eigenstresses.

This opt-in diagnostic reads the geometry and loading protocol, never the
previous solution as a predictor. It does not publish a safety factor.
"""
import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from elasticbem.quadratic_ground import QuadraticGround, audit_sites, fitting_sites, LIMIT
from elasticbem.integral_ground import IntegralGround, Parent, committed
from elasticbem.corner_ground import CornerGround
from elasticbem.precision import json_safe
from corner_refinement import refine_corner, repartition_surface


def check_saved_stage(saved, replayed):
    """Changing an earlier verdict or a flow residual must invalidate the replay."""
    for key in ("fs", "steps", "checks", "audit", "maximum_residual_kPa",
                "maximum_centre_plastic_strain", "maximum_panel_gap_m"):
        def compare(a, b):
            if isinstance(b, dict):
                return isinstance(a, dict) and set(a) == set(b) and all(compare(a[k], v) for k, v in b.items())
            if isinstance(b, list):
                return (isinstance(a, list) and len(a) == len(b)
                        and all(compare(x, y) for x, y in zip(a, b)))
            if isinstance(b, float):
                return type(a) in (int, float) and math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-10)
            return type(a) is type(b) and a == b
        if not compare(saved.get(key), json_safe(replayed[key])):
            raise ValueError(f"Saved stage mismatch: {key}")


def inputs(directory):
    model_data = (directory/"model.json").read_bytes()
    run_data = (directory/"result.json").read_bytes()
    model, original = json.loads(model_data), json.loads(run_data)
    if original.get("flow_model", "direct") != "direct" or original.get("baseline_evidence"):
        raise ValueError("A fresh direct-flow path is required")
    final = original["strength_factor"]
    factors = [original.get("initial_strength_factor", final)]
    factors.extend(s["fs"] for s in original.get("strength_path", []))
    loads = list(model["load_steps"])
    if (not np.isfinite(factors).all() or min(factors) <= 0 or factors[-1] != final
            or any(a >= b for a, b in zip(factors, factors[1:]))
            or not loads or loads[-1] != 2 or not np.isfinite(loads).all()
            or any(a >= b for a, b in zip([0.]+loads, loads))
            or original["accepted_state"]["factors"] != loads+[2.]*(len(factors)-1)):
        raise ValueError("Incomplete or inconsistent gravity/strength path")
    audit = original.get("spatial_audit", {})
    retained = [row["point"] for row in audit.get("retained_points", [])]
    if audit.get("worst") and audit["worst"]["point"] not in retained:
        retained.append(audit["worst"]["point"])
    hashes = [hashlib.sha256(data).hexdigest() for data in (model_data, run_data)]
    return model, factors, retained, hashes


def probe_groups(problem, path):
    groups = dict(getattr(problem, "monitors", {}))
    if path is not None:
        extra = json.loads(path.read_bytes())
        if not isinstance(extra, dict) or not extra or groups.keys() & extra.keys():
            raise ValueError("Expected uniquely named probe groups")
        groups.update(extra)
    if not groups:
        return {}, []
    points = []
    for name, group in groups.items():
        xy = np.asarray(group, float)
        if not name or xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
            raise ValueError("Expected nonempty groups of finite 2D probe coordinates")
        points.extend(xy.tolist())
    if len(points) > 4096:
        raise ValueError("Too many additional probes")
    from scipy.spatial import cKDTree
    fitted = np.vstack(((fitting_sites()@problem.vertices).reshape(-1, 2), problem.guards))
    if cKDTree(fitted).query(points)[0].min() <= 1e-10:
        raise ValueError("Audit probes must be independent of fitting sites")
    return groups, points


def summarize_groups(audit, groups, retained_count):
    excess = audit["retained_excess"]
    offset = retained_count
    audit["probe_groups"] = {}
    for name, points in groups.items():
        values = np.asarray(excess[offset:offset+len(points)])
        audit["probe_groups"][name] = dict(samples=len(points), over_limit=int(sum(values > LIMIT)),
            maximum_normalized_yield_excess=float(values.max()), worst=points[int(values.argmax())])
        offset += len(points)
    audit["retained_count"] = retained_count
    audit["retained_excess"] = excess[:retained_count]


def run(directory, out, verify=None, *, integral_flow=False, corner=None, levels=1, fraction=.5,
        probes=None, surface_panels=None, joint_controls=False, vertex_controls=False, source_penalty=0.):
    model, factors, retained, hashes = inputs(directory)
    refinement = None
    if corner is not None:
        integral_flow = True
        refinement = dict(point=list(corner), levels=levels, fraction=fraction,
                          original_cells=len(model["regions"][0]["plastic_support"]))
        model = refine_corner(model, corner, levels=levels, fraction=fraction)
        if surface_panels is not None:
            refinement["surface_panels"] = surface_panels
        if joint_controls:
            refinement["joint_controls"] = True
        if vertex_controls:
            refinement["vertex_controls"] = True
        if source_penalty:
            refinement["source_penalty"] = source_penalty
    elif (levels != 1 or fraction != .5 or surface_panels is not None
          or joint_controls or vertex_controls or source_penalty):
        raise ValueError("Refinement parameters require --corner")
    previous = None
    if verify:
        previous = json.loads(verify.read_bytes())
        if (previous.get("integral_flow", False) is not integral_flow
                or previous.get("corner_refinement") != refinement
                or previous["input_hashes"] != hashes or previous["strength_factors"] != factors
                or previous.get("yield_limit") != LIMIT or previous.get("retained_points") != retained
                or len(previous["stages"]) != len(factors)):
            raise ValueError("Saved field does not match the source and loading protocol")
    out.mkdir(parents=True, exist_ok=False)
    report = dict(status="UNRESOLVED_QUADRATIC_PATH", input_hashes=hashes, strength_factors=factors,
                  safety_factor_estimate=None, global_safety_factor=None, stages=[],
                  retained_points=retained, fitting_sites_per_triangle=len(fitting_sites()),
                  audit_sites_per_triangle=len(audit_sites()), yield_limit=LIMIT,
                  interpretation="Sampled yield only. Full flow compatibility and uniqueness are not certified.")
    if integral_flow:
        report.update(integral_flow=True, interpretation=(
            "Separate local MC and projected P2 stresses. Cell means, sampled flow and raw yield "
            "are checked. Continuum compatibility, mesh convergence and uniqueness are not certified."))

    def save():
        temp = out/"quadratic.json.tmp"
        temp.write_text(json.dumps(json_safe(report), allow_nan=False, indent=2), encoding="utf-8")
        temp.replace(out/"quadratic.json")

    save()
    try:
        if refinement:
            report["corner_refinement"] = refinement
            if surface_panels is not None:
                original = CornerGround(model, corner)
                model = repartition_surface(model, corner, surface_panels, levels)
                report["original_boundary_dof"] = original.n
            (out/"refined_model.json").write_text(json.dumps(model, allow_nan=False, indent=2), encoding="utf-8")
            p = CornerGround(model, corner, joint_controls=joint_controls,
                             vertex_controls=vertex_controls, source_penalty=source_penalty)
            if surface_panels is not None:
                # The free-surface monitor grid moves with the panels. Keep
                # all previous checks as well, without counting duplicates.
                from scipy.spatial import cKDTree
                previous_sites = np.asarray(original.monitors["free_surface"])
                distance = cKDTree(p.monitors["free_surface"]).query(previous_sites)[0]
                if np.any(distance > 1e-10):
                    p.monitors["original_surface"] = previous_sites[distance > 1e-10].tolist()
                if previous and previous.get("original_boundary_dof") != original.n:
                    raise ValueError("Saved original surface mismatch")
        else:
            p = IntegralGround(model) if integral_flow else QuadraticGround(model)
        groups, extra = probe_groups(p, probes)
        if groups:
            report["probe_groups"] = groups
        if previous and previous.get("probe_groups") != report.get("probe_groups"):
            raise ValueError("Saved audit probe groups mismatch")
        if groups:
            p.check_points(retained+extra)  # Reject ambiguous locations before dense assembly.
        if integral_flow:
            report["joint_probes"] = p.guards.tolist()
            if previous and previous.get("joint_probes") != report["joint_probes"]:
                raise ValueError("Saved joint controls mismatch")
        report.update(cells=p.m, boundary_dof=p.n, triangles=p.vertices.tolist())
        if previous and any(previous.get(k) != report[k] for k in
                            ("cells", "boundary_dof", "triangles", "audit_sites_per_triangle",
                             "fitting_sites_per_triangle")):
            raise ValueError("Saved geometry or sampling mismatch")
        print("Assembling quadratic sources", p.m, flush=True)
        p.assemble_quadratic()
        print("Assembling independent audit sites", flush=True)
        maps = p.audit_maps(retained+extra)
        history, local = (None,)*p.m, (None,)*len(maps[0])
        final_mat = p.bindings[0][2]
        friction = math.tan(math.radians(final_mat.phi_deg))*factors[-1]
        parent = np.zeros(p.response.shape[1])
        if integral_flow:
            histories = ((None,)*(p.m*len(p.weights)), local)
        for i, fs in enumerate(factors):
            parameters = replace(final_mat, phi_deg=math.degrees(math.atan(friction/fs)))
            sine = np.sin(np.radians(parameters.phi_deg))
            print("Checking full load", fs, flush=True)
            start = Parent(parent, committed(histories[0], parameters)) if integral_flow else parent
            if previous:
                saved = previous["stages"][i]
                x = np.asarray(saved["coefficients_kPa"], float)
                if x.shape != parent.shape or not np.isfinite(x).all() or saved["fs"] != fs:
                    raise ValueError("Invalid quadratic stage")
                iterations = None
            else:
                x, iterations = p.solve_coefficients(sine, start)
            residual, _ = p.evaluate(x, sine, start, 0.)
            if not np.isfinite(residual).all() or np.max(abs(residual)) >= 2e-11:
                raise ValueError("Quadratic residual replay failed")
            loads = model["load_steps"] if not i else [2.]
            field, steps = p.check_centres(x, parameters, history, loads)
            checks = p.physical_checks(field, parameters)
            audit, next_local, table = p.audit(field, parameters, maps, local)
            if groups:
                summarize_groups(audit, groups, len(retained))
            if refinement:
                audit["corner_gap_m"] = p.corner_gap(field.boundary_unknown).tolist()
            header = "cell,x_m,y_m,sxx_kPa,syy_kPa,szz_kPa,sxy_kPa,normalized_excess,flow_difference_kPa"
            if integral_flow:
                audit["integral"], histories, detail = p.check_integral(
                    field, parameters, maps, table, histories, loads)
                table = np.column_stack((table, detail))
                header += (",local_sxx_kPa,local_syy_kPa,local_szz_kPa,local_sxy_kPa,"
                           "projection_correction_kPa,local_flow_difference_kPa,"
                           "peak_relative_flow,peak_integral_residual,peak_eigenstress_error")
            stage = dict(fs=fs, iterations=iterations, coefficients_kPa=x.tolist(), steps=steps,
                         maximum_residual_kPa=float(np.max(abs(residual))), checks=checks, audit=audit,
                         maximum_centre_plastic_strain=max(s.equivalent_plastic_strain for s in field.plastic_states),
                         maximum_panel_gap_m=np.max(abs(p.jump(field.boundary_unknown)), initial=0.))
            if previous:
                check_saved_stage(saved, stage)
            np.savetxt(out/f"probes_{i+1:02}.csv", table, delimiter=",", comments="", header=header)
            report["stages"].append(stage)
            parent, history, local = x, field.plastic_states, next_local
            save()
            print("Maximum normalized yield excess", audit["maximum_normalized_yield_excess"], flush=True)
        passed = all(s["audit"]["passed"] for s in report["stages"])
        flow = all(s["audit"]["maximum_normalized_flow_difference"] <= 1e-8
                   for s in report["stages"])
        status = "SAMPLED_YIELD_PASSED" if passed else "UNRESOLVED_SPATIAL_VALIDATION"
        if integral_flow:
            # The original flow flag always describes the uncorrected P2
            # reconstruction, even when a local integral solution is present.
            local_ok = all(max(part[key] for key in ("maximum_normalized_flow_difference",
                            "maximum_normalized_integral_residual", "maximum_normalized_eigenstress_error")) <= 1e-8
                           for stage in report["stages"] for part in stage["audit"]["integral"].values())
            if previous and previous.get("sampled_integral_flow_passed") is not local_ok:
                raise ValueError("Invalid saved integral verdict")
            report["sampled_integral_flow_passed"] = local_ok
            if passed and local_ok:
                status = "SAMPLED_INTEGRAL_FLOW_PASSED"
        if previous and (previous["status"] != status or previous["sampled_yield_passed"] is not passed
                         or previous.get("sampled_flow_passed") is not flow
                         or previous.get("global_safety_factor") is not None
                         or previous.get("safety_factor_estimate") is not None):
            raise ValueError("Invalid saved verdict")
        report.update(status=status, sampled_yield_passed=passed, sampled_flow_passed=flow)
    except Exception as exc:
        report.update(error=str(exc))
        save()
        raise
    save()
    print(report["status"], flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path, help="Directory containing model.json and result.json")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--verify", type=Path, help="Replay saved quadratic.json without fitting")
    parser.add_argument("--integral-flow", action="store_true",
                        help="Couple local MC histories through a conservative P2 projection")
    parser.add_argument("--corner", type=float, nargs=2, metavar=("X", "Y"),
                        help="Refine a convex free/restrained junction and enable integral flow")
    parser.add_argument("--levels", type=int, default=1, help="Number of nested corner splits")
    parser.add_argument("--fraction", type=float, default=.5, help="Length fraction kept at the corner")
    parser.add_argument("--surface-panels", type=int,
                        help="Redistribute a straight free surface into N panels, then bisect the corner panel per level")
    parser.add_argument("--joint-controls", action="store_true",
                        help="Add close-range yield controls on both sides of free-surface joints")
    parser.add_argument("--vertex-controls", action="store_true",
                        help="Check yield near each interior vertex from all incident plastic cells")
    parser.add_argument("--source-penalty", type=float, default=0.,
                        help="Predictor weight on P2 source size and matching-edge jumps")
    parser.add_argument("--probes", type=Path, help="JSON groups of additional independent [x,y] probes")
    args = parser.parse_args()
    run(args.trial, args.out, args.verify, integral_flow=args.integral_flow, corner=args.corner,
        levels=args.levels, fraction=args.fraction, probes=args.probes, surface_panels=args.surface_panels,
        joint_controls=args.joint_controls, vertex_controls=args.vertex_controls,
        source_penalty=args.source_penalty)


if __name__ == "__main__":
    main()
