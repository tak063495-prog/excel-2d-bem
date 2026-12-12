"""Spatial convergence and independent deformation indicators for BEM SRM."""
from copy import copy
import json
import math
import numpy as np
from elasticbem.precision import json_safe


def write_state(problem, state, directory, threshold):
    """Export the exact committed triangular cell partition and plastic variables."""
    if state.factor != 2:
        raise ValueError("A full-load state is required")
    checks = problem.certify(state)
    u, _ = problem.boundary_fields(state)
    perimeter = squared = peak = 0.
    for reg, displacement in zip(problem.regions, u):
        mesh = reg["mesh"]
        z, weights = mesh.regular_rule(6)
        for e in range(mesh.ne):
            if not reg["assigned"][e]:
                continue
            nodes = displacement[mesh.nfield*e:mesh.nfield*(e+1)]
            _, jac, _ = mesh.geometry(e, z)
            values = np.linalg.norm(mesh.shape(z) @ nodes, axis=1)
            peak = max(peak, max(values))
            perimeter += weights @ jac
            squared += (weights*jac) @ (values**2)
    if perimeter <= 0:
        raise ValueError("No external boundary to sample")
    cells = []
    rows = []
    for (region, cell, material), plastic in zip(problem.bindings, state.plastic_states):
        vertices = np.asarray(cell.vertices, float)
        if vertices.shape != (3, 2):
            raise ValueError("SRM map requires a triangular plastic partition")
        cells.append(vertices)
        principal = np.linalg.eigvalsh(plastic.stress)[::-1]
        yield_kPa = max(material.yield_normals @ principal-material.intercept)
        rows.append([float(region), cell.measure, plastic.equivalent_plastic_strain, yield_kPa,
                     plastic.stress[0, 0], plastic.stress[1, 1], plastic.stress[0, 1]])
    values = np.asarray(rows)
    if not len(rows) or len(rows) != len(problem.bindings) or not np.isfinite(values).all():
        raise ValueError("Incomplete plastic cell data")
    names = ["region", "area_m2", "equivalent_plastic_strain", "yield_function_kPa",
             "sxx_kPa", "syy_kPa", "sxy_kPa"]
    np.savetxt(directory/"plastic_cells.csv",
               np.column_stack((np.asarray(cells).reshape(len(cells), 6), values)), delimiter=",",
               header="x1,y1,x2,y2,x3,y3,"+",".join(names), comments="")
    with (directory/"plastic_cells.vtk").open("w", encoding="ascii", newline="\n") as f:
        n = len(cells)
        f.write("# vtk DataFile Version 3.0\nCommitted plastic state\nASCII\nDATASET UNSTRUCTURED_GRID\n")
        f.write(f"POINTS {3*n} double\n")
        for x, y in np.asarray(cells).reshape(-1, 2):
            f.write(f"{x:.17g} {y:.17g} 0\n")
        f.write(f"CELLS {n} {4*n}\n")
        for i in range(n):
            f.write(f"3 {3*i} {3*i+1} {3*i+2}\n")
        f.write(f"CELL_TYPES {n}\n"+"5\n"*n+f"CELL_DATA {n}\n")
        for name, column in zip(names, values.T):
            f.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
            np.savetxt(f, column)
    area, strain = values[:, 1], values[:, 2]
    return json_safe(dict(boundary_dof=sum(a.size for a in u), cells=len(rows),
                          exterior_rms_displacement_m=math.sqrt(squared/perimeter),
                          exterior_peak_sample_m=peak, max_equivalent_plastic_strain=max(strain),
                          strain_threshold=threshold, plastic_area_fraction=area[strain >= threshold].sum()/area.sum(),
                          physical_checks=checks))


def assess_pair(previous, current, fs_limit, movement_limit, area_limit):
    """A repeated numerical upper estimate alone does not demonstrate refinement."""
    a, b = previous.get("measurements"), current.get("measurements")
    if not a or not b or previous["source_sha256"] != current["source_sha256"]:
        return dict(passed=False, reason="incomplete or mismatched evidence")
    if not (a["boundary_dof"] < b["boundary_dof"] and a["cells"] < b["cells"]):
        return dict(passed=False, reason="both boundary and cell partitions must refine")
    if any(s.get("status") != "CONVERGED_SRM_ESTIMATE" or not s.get("spatial_audit", {}).get("passed")
           for s in (previous, current)):
        return dict(passed=False, reason="two consecutive passing spatial checks required")
    fs = abs(current["safety_factor_estimate"]-previous["safety_factor_estimate"])
    ua, ub = a["exterior_rms_displacement_m"], b["exterior_rms_displacement_m"]
    movement = abs(ub-ua)/max(abs(ua), abs(ub), 1e-12)
    plastic = abs(a["plastic_area_fraction"]-b["plastic_area_fraction"])
    passed = fs <= fs_limit and movement <= movement_limit and plastic <= area_limit
    return dict(passed=passed, absolute_factor_change=fs,
                relative_movement_change=movement, absolute_plastic_area_change=plastic)


def refine(args, run, *, independent_static=None):
    if (args.baseline or args.stop_fs is not None or args.spatial_limit is None
            or not 2 <= args.levels <= 6 or not 1.1 <= args.refine_ratio <= 3
            or not all(math.isfinite(x) and x >= 0 for x in
                       (args.spatial_limit, args.mesh_fs_limit, args.movement_limit, args.area_limit))):
        raise ValueError("Refinement requires 2..6 levels, ratio 1.1..3, spatial tolerances and a fresh SRM")
    args.out.mkdir(parents=True, exist_ok=False)
    adaptive = getattr(args, "adaptive_cells", False)
    generations = []
    retained = []
    study = dict(status="UNRESOLVED_MESH_STUDY", levels=[], safety_factor_estimate=None,
                 controls=dict(ratio=args.refine_ratio, adaptive_cells=adaptive, spatial_limit=args.spatial_limit,
                               fs_limit=args.mesh_fs_limit, movement_limit=args.movement_limit,
                               area_limit=args.area_limit, strain_threshold=args.strain_threshold),
                 interpretation="Success is a mesh sensitivity screen, not a collapse proof or global lower bound.")
    if independent_static is not None:
        (args.out/"static_check.json").write_text(
            json.dumps(independent_static, indent=2, allow_nan=False), encoding="utf-8")
    previous = None
    for i in range(args.levels):
        a = copy(args)
        a.out = args.out/f"level_{i+1:02d}"
        a.levels = 1
        scale = args.refine_ratio**i
        for name in ("spacing", "surface_spacing", "cell_area", "cohesionless_cell_area", "surface_area"):
            if adaptive and "area" in name:
                continue
            value = getattr(a, name)
            if value is not None:
                setattr(a, name, value/(scale**2 if "area" in name else scale))
        try:
            if adaptive and previous is not None:
                from cell_refinement import plan_refinement
                parent = args.out/study["levels"][-1]["directory"]/"model.json"
                model = json.loads(parent.read_text(encoding="utf-8"))
                splits, retained = plan_refinement(model, previous["spatial_audit"])
                generations.append(splits)
                a.cell_splits = generations
                a.retained_points = retained
            run(a)
            report = json.loads((a.out/"result.json").read_text(encoding="utf-8"))
            if independent_static is not None:
                if independent_static["source_sha256"] != report["source_sha256"]:
                    study.pop("independent_static_check", None)
                    raise ValueError("Workbook changed during independent static check")
                study["independent_static_check"] = dict(
                    status=independent_static["status"], file="static_check.json",
                    static_factor_interval=independent_static["static_factor_interval"])
            level = {k: report.get(k) for k in ("status", "source_sha256", "strength_factor",
                                               "safety_factor_estimate", "measurements", "error_code")}
            audit = report.get("spatial_audit", {})
            level.update(directory=a.out.name, spacing=a.spacing, cell_area=a.cell_area,
                         spatial_excess=audit.get("maximum_normalized_yield_excess"),
                         centroid_excess=audit.get("centroid_maximum_normalized_yield_excess"),
                         area_weighted_mean_yield_excess_kPa=audit.get("area_weighted_mean_yield_excess_kPa"))
            if independent_static is not None and audit.get("worst"):
                from static_admissibility import compare_peak
                level["static_peak_comparison"] = compare_peak(
                    independent_static, report["strength_factor"], audit["worst"])
            if adaptive:
                level["refined_parent_cells"] = [index for index, _ in generations[-1]] if generations else []
                level["retained_points"] = audit.get("retained_points", [])
            if previous is not None:
                comparison = assess_pair(previous, report, args.mesh_fs_limit,
                                         args.movement_limit, args.area_limit)
                level["comparison"] = comparison
                if comparison["passed"]:
                    study.update(status="MESH_SCREEN_PASSED", safety_factor_estimate=report["safety_factor_estimate"])
            previous = report
        except (ValueError, RuntimeError, MemoryError, ArithmeticError) as error:
            level = dict(status="UNRESOLVED_LEVEL", directory=a.out.name, error=str(error))
        study["levels"].append(level)
        pending = args.out/"study.tmp"
        pending.write_text(json.dumps(json_safe(study), indent=2, allow_nan=False), encoding="utf-8")
        pending.replace(args.out/"study.json")
        if study["status"] == "MESH_SCREEN_PASSED" or level["status"] not in (
                "CONVERGED_SRM_ESTIMATE", "UNRESOLVED_SPATIAL_VALIDATION"):
            break
    return study
