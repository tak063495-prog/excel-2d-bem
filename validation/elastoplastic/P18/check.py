"""Reproduce the fixed-operator dense and BEM comparisons."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import root

from elasticbem.constitutive_mc import MCParameters, PlasticState, commit_trial, integrate
from elasticbem.coupled_elimination import CoupledElimination
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.plastic_support import PolynomialStress
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.seepage import HydraulicRegion
from verify_hydro import constant, insulated, region, support, wall


def relative(a, b):
    return float(np.linalg.norm(np.asarray(a)-b) / max(1e-10, np.linalg.norm(b)))


def nonlinear():
    # Independent full nonlinear system with a nonsymmetric trial law, and
    # both a direct fluid-source contribution and a local stress term.
    B = np.array([[4., .1, -.5], [.4, 3., -.9], [.33, .7, 1.8]])
    Q = np.array([[.3, -.2], [.6, .5], [.1, -.3]])
    L = np.array([[.5, .1, .2], [.2, .5, -.3]])
    R = np.array([[-.9, .1], [.2, -.7]])
    C = np.array([[.7, .4], [-.3, .6]])
    model = CoupledElimination(B, Q, L, R)
    full_old, reduced_old = np.zeros(3), np.zeros(3)
    full_plastic, reduced_plastic = np.zeros(2), np.zeros(2)
    errors = []
    for n in range(1, 7):
        load = .17*n*np.array([1., -.4, .8])
        past = np.diag([0., 0., .23])
        full_rhs = load + past @ full_old
        reduced_rhs = load + past @ reduced_old

        def full(z):
            y, p = z[:3], z[3:]
            return np.r_[B @ y-full_rhs-Q @ p,
                         p-full_plastic-.3*np.tanh(C @ (L @ y+R @ p))]

        intercept = model.history_observation(reduced_rhs)

        def reduced(p):
            return p-reduced_plastic-.3*np.tanh(C @ (intercept+model.action(p)))

        expected = root(full, np.r_[full_old, full_plastic], tol=1e-11)
        actual = root(reduced, reduced_plastic, tol=1e-11)
        assert expected.success and actual.success
        result = model.recover(reduced_rhs, actual.x)
        full_old, full_plastic = expected.x[:3], expected.x[3:]
        reduced_old, reduced_plastic = result.state, actual.x
        errors.append(max(relative(reduced_old, full_old), relative(reduced_plastic, full_plastic),
                          relative(result.observation, L @ full_old+R @ full_plastic), result.residual))

    direction = np.array([.4, -.9])
    step = 1e-5
    high = model.recover(reduced_rhs, reduced_plastic+step*direction).observation
    low = model.recover(reduced_rhs, reduced_plastic-step*direction).observation
    return dict(history=max(errors), action=relative((high-low)/(2*step), model.action(direction)))


def exact_mc():
    # A strain cell coupled to an elastic loading frame and a hydraulic drain.
    # Compare independent full and condensed implicit roots at each increment.
    errors, active = [], 0
    for psi in (8., 30.):
        material = MCParameters(E=300., nu=.25, c=4., phi_deg=30., psi_deg=psi)
        C = material.principal_C
        alpha, storage, discharge = .79, .038, .013
        B = np.block([[C + np.diag([260., 210., 190.]), np.full((3, 1), -alpha)],
                      [np.full((1, 3), alpha), np.array([[storage+discharge]])]])
        Q = np.vstack((np.eye(3), np.zeros((1, 3))))
        L = np.column_stack((C, np.zeros(3)))
        model = CoupledElimination(B, Q, L, -np.eye(3))
        full_parent, reduced_parent = PlasticState(), PlasticState()
        full_y, reduced_y, full_P, reduced_P = np.zeros(4), np.zeros(4), np.zeros(3), np.zeros(3)
        for axial in (-3., -11., -28., -65., -48., -22.):
            load = np.array([axial, 0., 1.])

            def rhs(previous):
                return np.r_[load, alpha*sum(previous[:3])+storage*previous[3]]

            full_b, reduced_b = rhs(full_y), rhs(reduced_y)
            def material_trial(y, parent):
                trial = integrate(np.diag(y[:3]), material, parent)
                return trial, C @ np.diag(trial.state.plastic_strain)

            def full(z):
                y, P = z[:4], z[4:]
                return np.r_[B @ y-full_b-Q @ P, P-material_trial(y, full_parent)[1]]

            def reduced(P):
                y = model.recover(reduced_b, P).state
                return P-material_trial(y, reduced_parent)[1]

            direct = root(full, np.r_[full_y, full_P], tol=1e-10)
            condensed = root(reduced, reduced_P, tol=1e-10)
            assert np.linalg.norm(full(direct.x)) < 1e-9
            assert np.linalg.norm(reduced(condensed.x)) < 1e-9
            full_y, full_P = direct.x[:4], direct.x[4:]
            reduced_P = condensed.x
            recovered = model.recover(reduced_b, reduced_P)
            reduced_y = recovered.state
            full_trial = material_trial(full_y, full_parent)[0]
            reduced_trial = material_trial(reduced_y, reduced_parent)[0]
            full_parent = commit_trial(full_parent, full_trial)
            reduced_parent = commit_trial(reduced_parent, reduced_trial)
            active += bool(reduced_trial.active_faces)
            errors.extend((relative(recovered.observation, np.diag(full_parent.stress)),
                           relative(reduced_y, full_y),
                           relative(reduced_parent.plastic_strain, full_parent.plastic_strain),
                           recovered.residual))
    assert active >= 2
    return dict(history=max(errors))



def bem(d):
    cell = support(d)
    spec, _ = region("column", d, nu=.23)
    vertices = np.asarray(spec["vertices"])
    bcs = []
    for i, conn in enumerate(spec["elements"]):
        face = vertices[conn]
        kinds = ["u" if np.allclose(face[:, j], 0.)
                 or (j > 0 and np.allclose(face[:, j], 1.)) else "t" for j in range(d)]
        load = [-10. if j == 0 and np.allclose(face[:, j], 1.) else 0. for j in range(d)]
        bcs.append(dict(elements=[i], type=kinds, values=load))
    spec["boundary_conditions"] = bcs
    mechanics = OneWayElasticity(dict(dimension=d, regions=[spec], solver=dict(backend="dense"),
                                      integration=dict(boundary_order=24, self_order=64)))
    mesh = mechanics.actions.regions[0]["mesh"]
    bc = insulated(mesh)
    model = FixedStressBEM(mechanics, [HydraulicRegion(mesh, .8, bc)], (), [[cell]], [.023],
                           [.78], conserve_mass=True)
    old = model.state_from_fields([lambda x: 9.81*(1-x[:, -1])], [constant(0.)])
    full_old = reduced_old = old
    errors, mass, residuals, checks = [], [], [], []
    previous_cache = None
    sequence = (.2, .2, .3)
    for step, dt in enumerate(sequence, 1):
        stress = PolynomialStress(cell.center, {(0,)*d: np.diag([2., .7, .2])*step})
        plastic = [[(cell, stress)]]
        full = model.advance(full_old, [0.], dt, monolithic=True, plastic=plastic)
        reduced = model.advance(reduced_old, [0.], dt, reduced=True, plastic=plastic)
        reused = model._reduced_operator is previous_cache
        checks.append(reused == (step == 2))
        previous_cache = model._reduced_operator
        points = np.asarray([cell.center])
        z1, z2 = full.mechanics.evaluate(0, points), reduced.mechanics.evaluate(0, points)
        errors.extend(relative(a, b) for a, b in zip(z2, z1))
        errors.extend((relative(reduced.state.pressure, full.state.pressure),
                       relative(reduced.state.volume_strain, full.state.volume_strain)))
        mass.extend((full.global_relative_mass_error, reduced.global_relative_mass_error))
        residuals.extend((full.iterations[-1], reduced.iterations[-1]))
        full_old, reduced_old = full.state, reduced.state
    if d == 3:
        return dict(history=max(errors), mass=max(mass), residual=max(residuals),
                    cache_mismatches=checks.count(False))

    # Hydrostatic equilibrium is analytic across Neumann/Dirichlet changes.
    cache_model = FixedStressBEM(mechanics, [HydraulicRegion(mesh, .8, bc)], (), [[cell]],
                                 [.023], [0.], conserve_mass=True)
    p = lambda x: 9.81*(1-x[:, -1])
    elastic = mechanics.solve([[]], [0.])
    material = mechanics.actions.regions[0]["mat"]
    def strain(x):
        return (np.trace(elastic.evaluate(0, x)[2], axis1=1, axis2=2)
                * (1-2*material.nu)/material.E)

    state = cache_model.state_from_fields([p], [strain])
    cache_model.advance(state, [0.], .2, reduced=True)
    previous = cache_model._reduced_operator
    for panel in wall(mesh, 1.):
        bc[panel] = ("head", 1.)
    drained = cache_model.advance(state, [0.], .2, reduced=True)
    checks.append(cache_model._reduced_operator is not previous)
    errors.append(relative(drained.state.pressure, np.array(state.pressure)))
    return dict(history=max(errors), mass=max(mass), residual=max(residuals),
                cache_mismatches=checks.count(False))


def main(path):
    limits = dict(history=1e-6, action=1e-8, mass=1e-7, residual=1e-8, cache_mismatches=0)
    cases, failures = {}, []
    for name, check in (("nonlinear_algebra", nonlinear), ("exact_MC_cell", exact_mc),
                        ("2D_BEM", lambda: bem(2)), ("3D_BEM", lambda: bem(3))):
        try:
            metrics = check()
            cases[name] = metrics
            failures.extend(f"{name}/{metric}" for metric, value in metrics.items()
                            if not np.isfinite(value) or value > limits[metric])
        except (ArithmeticError, AssertionError, RuntimeError, ValueError) as error:
            cases[name] = {"exception": f"{type(error).__name__}: {error}"}
            failures.append(name)
        print(name, "FAIL" if any(x.split("/")[0] == name for x in failures) else "PASS", flush=True)
    report = dict(reduction_checks="FAIL" if failures else "PASS", phase_gate="UNDETERMINED",
                  limits=limits, cases=cases, failures=failures)
    Path(path).write_text(json.dumps(report, indent=2)+"\n")
    print(report["reduction_checks"], failures)
    return bool(failures)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
