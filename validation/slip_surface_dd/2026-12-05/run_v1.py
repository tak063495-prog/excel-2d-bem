"""Run with the project source on PYTHONPATH from any working directory."""
import argparse
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from elasticbem.gravity import measure
from elasticbem.model import solve_model
from elasticbem.precision import fields, json_safe
from elasticbem.slip_surface_dd.geometry import polygon_region, surface_graph
from elasticbem.slip_surface_dd.stress import interior_stress

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CONFIG = json.loads((HERE / "inputs.json").read_text())
DOCS = ROOT / "docs/elastoplastic_bem"
MANIFEST = json.loads((ROOT / CONFIG["slope_manifest"]).read_text())
POLICY = json.loads((DOCS / "p8_srm_acceptance_v2.json").read_text())


def write_json(name, value):
    (HERE / name).write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")


def slope_model(spacing):
    material = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
    region, _ = polygon_region("slope", MANIFEST["vertices"],
                               [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]], material, spacing)
    return dict(dimension=2, state="plane_strain", regions=[region], solver=dict(backend="dense"))


def equilibrium(mesh, material, traction):
    sx, sw = mesh.regular_rule(8)
    integrated = np.zeros(2)
    shape = mesh.shape(sx)
    for panel, nodal in enumerate(traction.reshape(-1, mesh.nfield, 2)):
        _, jacobian, _ = mesh.geometry(panel, sx)
        integrated += (sw * jacobian) @ (shape @ nodal)
    weight = measure(mesh) * material.body_force
    return dict(reaction_kN_m=integrated, body_force_kN_m=weight,
                relative_error=np.linalg.norm(integrated + weight) / max(1, np.linalg.norm(weight)))


def stresses(points, region, displacement, traction, **options):
    return interior_stress(points, region["mesh"], region["mat"], displacement, traction, **options)


def draw(name, boundary, cases):
    polygon = np.asarray(boundary)
    lo, hi = polygon.min(axis=0), polygon.max(axis=0)
    scale = min(720 / (hi[0] - lo[0]), 380 / (hi[1] - lo[1]))
    def coords(points):
        return " ".join(f"{45+(x-lo[0])*scale:.2f},{420-(y-lo[1])*scale:.2f}" for x, y in points)
    lines = [f'<polygon points="{coords(polygon)}" fill="#eef1f4" stroke="#263746"/>']
    for index, (label, points) in enumerate(cases):
        color = ["#aa3434", "#266347", "#244ca0", "#852788"][index % 4]
        lines.append(f'<polyline points="{coords(points)}" fill="none" stroke="{color}" stroke-width="2" stroke-dasharray="{index * 2} {index * 2}"/>')
        lines.append(f'<text x="{55+index*175}" y="450" fill="{color}">{label}</text>')
    (HERE / name).write_text('<svg xmlns="http://www.w3.org/2000/svg" width="810" height="470">' + "\n".join(lines) + "</svg>\n")


def run(quick=False, sensitivity=False):
    levels = CONFIG["slope_sensitivity_levels"] if sensitivity else CONFIG["slope_levels"]
    rows = []
    for mesh_spacing, search_spacing in levels[:1 if quick else None]:
        model = slope_model(mesh_spacing)
        regions, u, t, report = solve_model(model)
        if not report["converged"]:
            raise RuntimeError(report)
        graph = surface_graph(CONFIG["slope_ground_m"], search_spacing, CONFIG["entry_x_m"],
                              CONFIG["exit_x_m"], max_slope=CONFIG["max_path_slope"])
        samples, inverse = np.unique(graph.samples.reshape(-1, 2), axis=0, return_inverse=True)
        stress, check = stresses(samples, regions[0], u[0], t[0], check_inside=False)
        if not check["quadrature_converged"]:
            raise RuntimeError(check)
        indices = np.linspace(0, len(samples)-1, CONFIG["stress_backend_comparison_samples"], dtype=int)
        reference = stress[indices]
        mesh, mat = regions[0]["mesh"], regions[0]["mat"]
        _, p0_stress, p0_check = fields(samples[indices], mesh, mat, u[0], t[0])
        fast, fast_check = stresses(samples[indices], regions[0], u[0], t[0], backend="fmm")
        discrepancy = lambda comparison: float(np.linalg.norm(comparison-reference) / np.linalg.norm(reference))
        fmm_error = discrepancy(fast)
        direct_error = discrepancy(p0_stress)
        cases = []
        for case, policy_case in zip(MANIFEST["cases"], POLICY["cases"]):
            result = graph.minimize(stress[inverse, :2, :2].reshape(*graph.samples.shape[:2], 2, 2),
                                    case["c"], np.tan(np.deg2rad(case["phi_deg"])))
            cases.append(dict(id=case["id"], ratio=result.ratio, iteration_count=result.iterations,
                              line_m=graph.points[list(result.nodes)], resistance_kN_m=result.resistance,
                              driving_kN_m=result.driving, reference_range=policy_case["acceptance_range"],
                              relative_espfem=(result.ratio / case["espfem"] - 1),
                              relative_fem=(result.ratio / case["fem"] - 1)))
        print(f"h={mesh_spacing:g}/{search_spacing:g} m, samples={len(samples)}, FMM relative error={fmm_error:g}, ratios={[round(c['ratio'], 6) for c in cases]}", flush=True)
        rows.append(dict(mesh_spacing_m=mesh_spacing, search_spacing_m=search_spacing, boundary_panels=mesh.ne,
                         input_model=model, solve=report, balance=equilibrium(mesh, mat, t[0]),
                         quadrature=check, fmm=fast_check, fmm_relative_L2=fmm_error,
                         fmm_max_kPa=float(np.max(abs(fast-reference))), fmm_action_pass=bool(
                             fast_check["quadrature_converged"] and fast_check["far_pairs"] > 0 and fmm_error <= 1e-5),
                         direct_to_P0_relative_L2=direct_error,
                         direct_to_P0_pass=bool(all(p["converged"] for p in p0_check) and direct_error <= 1e-6),
                         cases=cases))
    if sensitivity and not quick:
        write_json("v1-sensitivity.json", rows)
    elif not quick:
        draw("v1-slope-lines.svg", MANIFEST["vertices"],
             [(f"{c['id']}  {c['ratio']:.4f}", c["line_m"]) for c in rows[-1]["cases"]])
        write_json("v1.json", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--sensitivity", action="store_true")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.quick, args.sensitivity)
