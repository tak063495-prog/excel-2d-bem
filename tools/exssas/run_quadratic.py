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
from elasticbem.precision import json_safe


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


def run(directory, out, verify=None):
    model, factors, retained, hashes = inputs(directory)
    previous = None
    if verify:
        previous = json.loads(verify.read_bytes())
        if (previous["input_hashes"] != hashes or previous["strength_factors"] != factors
                or previous.get("yield_limit") != LIMIT or previous.get("retained_points") != retained
                or len(previous["stages"]) != len(factors)):
            raise ValueError("Saved field does not match the source and loading protocol")
    out.mkdir(parents=True, exist_ok=False)
    report = dict(status="UNRESOLVED_QUADRATIC_PATH", input_hashes=hashes, strength_factors=factors,
                  safety_factor_estimate=None, global_safety_factor=None, stages=[],
                  retained_points=retained, fitting_sites_per_triangle=len(fitting_sites()),
                  audit_sites_per_triangle=len(audit_sites()), yield_limit=LIMIT,
                  interpretation="Sampled yield only. Full flow compatibility and uniqueness are not certified.")

    def save():
        temp = out/"quadratic.json.tmp"
        temp.write_text(json.dumps(json_safe(report), allow_nan=False, indent=2), encoding="utf-8")
        temp.replace(out/"quadratic.json")

    save()
    try:
        p = QuadraticGround(model)
        report.update(cells=p.m, boundary_dof=p.n, triangles=p.vertices.tolist())
        if previous and any(previous.get(k) != report[k] for k in
                            ("cells", "boundary_dof", "triangles", "audit_sites_per_triangle",
                             "fitting_sites_per_triangle")):
            raise ValueError("Saved geometry or sampling mismatch")
        print("Assembling quadratic sources", p.m, flush=True)
        p.assemble_quadratic()
        print("Assembling independent audit sites", flush=True)
        maps = p.audit_maps(retained)
        history, local = (None,)*p.m, (None,)*len(maps[0])
        final_mat = p.bindings[0][2]
        friction = math.tan(math.radians(final_mat.phi_deg))*factors[-1]
        parent = np.zeros(p.response.shape[1])
        for i, fs in enumerate(factors):
            parameters = replace(final_mat, phi_deg=math.degrees(math.atan(friction/fs)))
            sine = np.sin(np.radians(parameters.phi_deg))
            print("Checking full load", fs, flush=True)
            if previous:
                saved = previous["stages"][i]
                x = np.asarray(saved["coefficients_kPa"], float)
                if x.shape != parent.shape or not np.isfinite(x).all() or saved["fs"] != fs:
                    raise ValueError("Invalid quadratic stage")
                iterations = None
            else:
                x, iterations = p.solve_coefficients(sine, parent)
            residual, _ = p.evaluate(x, sine, parent, 0.)
            if not np.isfinite(residual).all() or np.max(abs(residual)) >= 2e-11:
                raise ValueError("Quadratic residual replay failed")
            loads = model["load_steps"] if not i else [2.]
            field, steps = p.check_centres(x, parameters, history, loads)
            checks = p.physical_checks(field, parameters)
            audit, next_local, table = p.audit(field, parameters, maps, local)
            stage = dict(fs=fs, iterations=iterations, coefficients_kPa=x.tolist(), steps=steps,
                         maximum_residual_kPa=float(np.max(abs(residual))), checks=checks, audit=audit,
                         maximum_centre_plastic_strain=max(s.equivalent_plastic_strain for s in field.plastic_states),
                         maximum_panel_gap_m=np.max(abs(p.jump(field.boundary_unknown)), initial=0.))
            if previous:
                check_saved_stage(saved, stage)
            np.savetxt(out/f"probes_{i+1:02}.csv", table, delimiter=",", comments="",
                       header="cell,x_m,y_m,sxx_kPa,syy_kPa,szz_kPa,sxy_kPa,normalized_excess,flow_difference_kPa")
            report["stages"].append(stage)
            parent, history, local = x, field.plastic_states, next_local
            save()
            print("Maximum normalized yield excess", audit["maximum_normalized_yield_excess"], flush=True)
        passed = all(s["audit"]["passed"] for s in report["stages"])
        flow = all(s["audit"]["maximum_normalized_flow_difference"] <= 1e-8
                   for s in report["stages"])
        status = "SAMPLED_YIELD_PASSED" if passed else "UNRESOLVED_SPATIAL_VALIDATION"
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
    args = parser.parse_args()
    run(args.trial, args.out, args.verify)


if __name__ == "__main__":
    main()
