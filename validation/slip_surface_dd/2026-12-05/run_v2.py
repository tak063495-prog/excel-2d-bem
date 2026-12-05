"""Assess finite-domain elastic strip loading and endpoint sensitivity."""
import numpy as np
from threadpoolctl import threadpool_limits

from elasticbem.model import solve_model
from elasticbem.slip_surface_dd.geometry import polygon_region, surface_graph
from run_v1 import draw, equilibrium, stresses, write_json


def run():
    results = []
    for half_width, depth, spacing in [(4., 4., .5), (8., 8., .5), (12., 12., .5)]:
        half_footing = .5
        boundary = [(-half_width, -depth), (half_width, -depth), (half_width, 0),
                    (half_footing, 0), (-half_footing, 0), (-half_width, 0)]
        conditions = [("uu", [0, 0]), ("ut", [0, 0]), ("tt", [0, 0]),
                      ("tt", [0, -1]), ("tt", [0, 0]), ("ut", [0, 0])]
        region, _ = polygon_region("footing", boundary, conditions, dict(E=14000, nu=.3), spacing)
        model = dict(dimension=2, state="plane_strain", solver=dict(backend="dense"), regions=[region])
        regions, u, t, report = solve_model(model)
        if not report["converged"]:
            raise RuntimeError(report)
        distances = np.array([.5, .25, .125, .0625, .03125])
        center = np.c_[np.zeros(len(distances)), -distances]
        edge = np.c_[np.full(len(distances), half_footing), -distances]
        field, check = stresses(np.r_[center, edge], regions[0], u[0], t[0])
        analytic = -2 / np.pi * (np.arctan(half_footing / distances)
                                + half_footing * distances / (half_footing**2 + distances**2))
        # A trial family emerging from beneath the loaded footprint. The ratio
        # scales linearly with inverse pressure since the material is elastic.
        graph = surface_graph([[-half_width, 0], [half_width, 0]], .25,
                              [-.5, .25], [.75, 3], floor=-min(3, depth))
        samples = graph.samples.reshape(-1, 2)
        trial_field, trial_check = stresses(samples, regions[0], u[0], t[0], check_inside=False)
        trial = graph.minimize(trial_field[:, :2, :2].reshape(*graph.samples.shape[:2], 2, 2), 1, 0)
        line = graph.points[list(trial.nodes)]
        print(f"half-width={half_width:g}, depth={depth:g}, diagnostic q/c={trial.ratio:.6f}, quadrature={trial_check['quadrature_converged']}", flush=True)
        results.append(dict(input_model=model, half_width_m=half_width, depth_m=depth,
                            signed_vertical_balance=equilibrium(regions[0]["mesh"], regions[0]["mat"], t[0]),
                            solve=report, edge_distance_m=distances, edge_stress_per_q=field[len(distances):],
                            center_sigma_yy_per_q=field[:len(distances), 1, 1], halfspace_center_sigma_yy_per_q=analytic,
                            point_quadrature=check, search_quadrature=trial_check,
                            diagnostic_q_over_c=trial.ratio, prandtl_q_over_c=2 + np.pi,
                            relative_diagnostic_difference=trial.ratio / (2 + np.pi) - 1,
                            certified_ultimate_q_over_c=None, status="UNDETERMINED",
                            line_m=line))
    write_json("v2.json", results)
    draw("v2-footing-line.svg", boundary, [(f"Diagnostic q/c {trial.ratio:.4f}", line)])


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
