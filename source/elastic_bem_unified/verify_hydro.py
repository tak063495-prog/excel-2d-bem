"""Reproducible analytical checks for the Python hydro-mechanical work."""
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from elasticbem import Mesh
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.plastic_support import SupportCell
from elasticbem.poroelastic import (
    FluidHistoryCell, LinearBiotStep, OneWayElasticity, PressureCell,
    backward_euler_seepage,
)
from elasticbem.seepage import HydraulicInterface, HydraulicRegion, _RegionOperator, solve_seepage
from generate_examples import box_mesh, region


def constant(value):
    return lambda x: np.full(len(x), value)


def box(dimension, resolution, lower=0., upper=1.):
    lo = [lower] + [0.] * (dimension - 1)
    hi = [upper] + [1.] * (dimension - 1)
    vertices, elements, _ = box_mesh(dimension, resolution, lower=lo, upper=hi)
    return Mesh(vertices, elements, dimension, 2, dict(boundary_order=24, self_order=56))


def wall(mesh, location):
    return [i for i, face in enumerate(mesh.curves) if np.allclose(face[:, 0], location)]


def insulated(mesh):
    return {e: ("flux", 0.) for e in range(mesh.ne)}


def hydraulic_errors(result, region_id, points, exact_head, exact_flux):
    h, p, j = result.evaluate(region_id, points)
    return {
        "head_absolute": float(np.max(abs(h - exact_head))),
        "pressure_absolute_kPa": float(np.max(abs(p - 9.81 * (exact_head - points[:, -1])))),
        "flux_absolute_m_s": float(np.max(abs(j - exact_flux))),
        "boundary_residual": result.residual,
        "net_boundary_flux_m3_s": max(map(abs, result.net_boundary_flux)),
        "interface_flux_defect_m3_s": max(map(abs, result.interface_flux_defect), default=0.),
    }


def steady(dimension, resolution, case):
    a = box(dimension, resolution)
    scale = 0.02
    conditions = insulated(a)
    points = np.array([[x] + [0.5] * (dimension - 1) for x in [.25, .5, .75]])
    direction = np.eye(dimension)[0]
    if case == "layered":
        b = box(dimension, resolution, 1., 2.)
        conditions_b = insulated(b)
        for e in wall(a, 0.):
            conditions[e] = ("head", 3.)
        for e in wall(b, 2.):
            conditions_b[e] = ("head", 0.)
        pair = []
        for e in wall(a, 1.):
            f = min(wall(b, 1.), key=lambda f: np.linalg.norm(
                a.curves[e].mean(axis=0) - b.curves[f].mean(axis=0)))
            pair.append(HydraulicInterface((0, e), (1, f)))
            del conditions[e], conditions_b[f]
        result = solve_seepage([HydraulicRegion(a, scale, conditions),
                                HydraulicRegion(b, 2 * scale, conditions_b)], pair)
        err1 = hydraulic_errors(result, 0, points, 3 - 2 * points[:, 0], 2 * scale * direction)
        points += direction
        err2 = hydraulic_errors(result, 1, points, 2 - points[:, 0], 2 * scale * direction)
        return {k: max(err1[k], err2[k]) for k in err1}
    if case == "gradient":
        for e in wall(a, 0.) + wall(a, 1.):
            conditions[e] = ("pressure", lambda x: 9.81 * (2 - x[:, 0] - x[:, -1]))
    elif case == "neumann":
        for e in wall(a, 0.):
            conditions[e] = ("flux", -scale)
        for e in wall(a, 1.):
            conditions[e] = ("flux", scale)
        bad = conditions.copy()
        bad[wall(a, 0.)[0]] = ("flux", scale)
        try:
            solve_seepage([HydraulicRegion(a, scale, bad)])
        except ValueError as exc:
            if "Incompatible pure-Neumann" not in str(exc):
                raise
        else:
            raise AssertionError("Unbalanced Neumann accepted")
    result = solve_seepage([HydraulicRegion(a, scale, conditions)], gauge_head=1.5)
    if case == "zero":
        return hydraulic_errors(result, 0, points, 1.5, np.zeros(dimension))
    return hydraulic_errors(result, 0, points, 2 - points[:, 0], scale * direction)


def support(dimension):
    if dimension == 2:
        return SupportCell([[0, 0], [1, 0], [1, 1], [0, 1]])
    return SupportCell([[i, j, k] for i in range(2) for j in range(2) for k in range(2)])


def one_way(dimension):
    body = 20.
    alpha = .75
    vertical = np.eye(dimension)[0]
    spec, _ = region("column", dimension)
    spec["material"]["gamma"] = body
    vertices = np.asarray(spec["vertices"])
    spec["boundary_conditions"] = []
    for e, ids in enumerate(spec["elements"]):
        x = vertices[ids]
        if np.allclose(x[:, 0], 0.):
            types = ["u"] * dimension
        else:
            types = ["t"] * dimension
            for j in range(1, dimension):
                if np.allclose(x[:, j], 0.) or np.allclose(x[:, j], 1.):
                    types[j] = "u"
        spec["boundary_conditions"].append(dict(elements=[e], type=types, values=[0.] * dimension))
    model = dict(dimension=dimension, regions=[spec], gravity_direction=(-vertical).tolist(),
                 solver=dict(backend="dense"), integration=dict(boundary_order=24, self_order=64))
    mechanical = OneWayElasticity(model)
    mesh = mechanical.actions.regions[0]["mesh"]
    bc = insulated(mesh)
    for e in wall(mesh, 1.):
        bc[e] = ("pressure", 0.)
    flow = solve_seepage([HydraulicRegion(mesh, .02, bc)], vertical=vertical)
    cell = support(dimension)
    points = np.array([[x] + [.5] * (dimension - 1) for x in [.25, .5, .75]])
    fit = np.array([[x] + [.5] * (dimension - 1) for x in [.2, .8]])
    fit_h = flow.evaluate(0, fit)[1]
    coeff = np.polynomial.polynomial.polyfit(fit[:, 0] - .5, fit_h, 1)
    pressure = PressureCell(cell, {(0,) * dimension: coeff[0], (1,) + (0,) * (dimension - 1): coeff[1]})
    result = mechanical.solve([[pressure]], [alpha])
    u, total, effective, p = result.evaluate(0, points)
    material = mechanical.actions.regions[0]["mat"]
    exact_p = 9.81 * (1 - points[:, 0])
    weight = body - alpha * 9.81
    exact_u = weight * (.5 * points[:, 0]**2 - points[:, 0]) / (material.lam + 2 * material.mu)
    strain = np.zeros((len(points), dimension, dimension))
    strain[:, 0, 0] = -weight * (1 - points[:, 0]) / (material.lam + 2 * material.mu)
    exact_effective = material.stress(strain)
    exact_total = exact_effective - alpha * exact_p[:, None, None] * np.eye(3)
    return {
        "pressure_error_kPa": float(np.max(abs(p - exact_p))),
        "settlement_relative": float(np.linalg.norm(u[:, 0] - exact_u) / np.linalg.norm(exact_u)),
        "effective_stress_relative": float(np.linalg.norm(effective - exact_effective) / np.linalg.norm(exact_effective)),
        "total_stress_relative": float(np.linalg.norm(total - exact_total) / np.linalg.norm(exact_total)),
        "boundary_residual": result.boundary_residual,
    }


def transient(dimension, storage, dt):
    mesh = box(dimension, 1)
    cell = support(dimension)
    old = constant(0.3)
    conductivity = .02
    beta = storage / dt
    # p=0.3+x(1-x); head adds elevation. Exact q follows by substitution.
    exact = lambda x: .3 + x[:, 0] * (1 - x[:, 0])
    source = lambda x: beta * (exact(x) - .3) + 2 * conductivity / 9.81
    bc = {e: ("pressure", exact) for e in range(mesh.ne)}
    data = FluidHistoryCell(cell, old, constant(0.), source)
    result = backward_euler_seepage([HydraulicRegion(mesh, conductivity, bc)], (),
                                    [[data]], [storage], [0.], dt)
    points = np.array([[x] + [.5] * (dimension - 1) for x in [.2, .5, .7]])
    flux = -conductivity * (np.eye(dimension)[-1] +
                           ((1 - 2 * points[:, 0]) / 9.81)[:, None] * np.eye(dimension)[0])
    checks = hydraulic_errors(result, 0, points, exact(points) / 9.81 + points[:, -1], flux)
    checks["boundary_flux_error_m3_s"] = abs(result.net_boundary_flux[0] - 2 * conductivity / 9.81)
    # The exact volume integral of q - S*(p_new-p_old)/dt is 2k/gamma.
    checks["relative_mass_error"] = checks["boundary_flux_error_m3_s"] / (2 * conductivity / 9.81)
    return checks


def transient_volume_oracle(dimension, shift):
    """Compare radial support integration to independent tensor volume quadrature."""
    from scipy.special import roots_legendre, k0
    from itertools import product

    cell = support(dimension)
    k = .02
    operator = _RegionOperator(HydraulicRegion(box(dimension, 1), k, {}, storage_rate=k * shift**2))
    x = np.broadcast_to(1.4, (1, dimension))
    fn = lambda y: 1 + np.sum(y*y, axis=1)
    value = operator.source_action(x, [(cell, fn)])[0]
    nodes, weights = roots_legendre(28)
    q = .5 * (np.array(list(product(nodes, repeat=dimension))) + 1)
    w = .5**dimension * np.prod(list(product(weights, repeat=dimension)), axis=1)
    r = np.linalg.norm(q - x, axis=1)
    if dimension == 2:
        kernel = (k0(shift * r) if shift else np.log(2 / r)) / (2 * np.pi)
    else:
        kernel = np.exp(-shift*r) / (4 * np.pi * r)
    reference = w @ (kernel * fn(q)) / k
    return {"relative_action_error": float(abs(value - reference) / abs(reference))}


def undrained_bem(alpha, dt, storage, conductivity, nu):
    """Exact uniaxial increment about an equilibrated hydrostatic state."""
    d = 2
    cell = support(d)
    spec, _ = region("column", d, nu=nu)
    vertices = np.asarray(spec["vertices"])
    bcs = []
    end = None
    for i, conn in enumerate(spec["elements"]):
        x = vertices[conn]
        if np.allclose(x[:, 0], 0.):
            kinds = ["u", "u"]
        elif np.allclose(x[:, 0], 1.):
            kinds = ["t", "t"]
            end = i
        else:
            kinds = ["t", "u"]
        bcs.append(dict(elements=[i], type=kinds, values=[0., 0.]))
    spec["boundary_conditions"] = bcs
    model = dict(dimension=d, regions=[spec], solver=dict(backend="dense"),
                 integration=dict(boundary_order=24, self_order=64))
    baseline = OneWayElasticity(model)
    spec["boundary_conditions"][end]["values"][0] = -20.
    mechanics = OneWayElasticity(model)
    mesh = mechanics.actions.regions[0]["mesh"]
    material = mechanics.actions.regions[0]["mat"]
    problem = FixedStressBEM(mechanics, [HydraulicRegion(mesh, conductivity, insulated(mesh))],
                             (), [[cell]], [storage], [alpha])
    hydrostatic = lambda x: 9.81 * (1 - x[:, 1])
    base = baseline.solve([[PressureCell(cell, {(0, 0): 4.905, (0, 1): -9.81})]], [alpha])
    def initial_strain(points):
        stress = base.evaluate(0, points)[2]
        return np.trace(stress, axis1=1, axis2=2) * (1 - 2 * material.nu) / material.E
    initial = problem.state_from_fields([hydrostatic], [initial_strain])
    answer = problem.advance(initial, [constant(0.)], dt)
    direct = problem.advance(initial, [constant(0.)], dt, monolithic=True)
    uniaxial = -20 / (material.lam + 2 * material.mu + alpha**2 / storage)
    p_delta = -alpha * uniaxial / storage
    pressure = np.asarray(answer.state.pressure) - initial.pressure
    strain = np.asarray(answer.state.volume_strain) - initial.volume_strain
    return {
        "pressure_error_kPa": float(np.max(abs(pressure - p_delta))),
        "strain_relative_error": float(np.max(abs(strain - uniaxial)) / abs(uniaxial)),
        "monolithic_pressure_relative": float(np.linalg.norm(
            np.asarray(answer.state.pressure) - direct.state.pressure) / np.linalg.norm(direct.state.pressure)),
        "physical_residual": answer.iterations[-1],
        "relative_mass_error": answer.global_relative_mass_error,
        "iterations": len(answer.iterations),
    }


def block_case(coupling, dt, constrained_storage):
    A = np.array([[4., -1., 0.], [-1., 4., -1.], [0., -1., 3.]])
    Q = coupling * np.array([[1., 0.], [.3, .5], [0., -1.]])
    B = Q.T
    M = constrained_storage * np.diag([1., 2.])
    K = np.array([[2., -1.], [-1., 1.]])
    L = B @ np.linalg.solve(A, Q)
    problem = LinearBiotStep(A, Q, B, M, K, L)
    u, p = np.array([.2, .1, -.2]), np.array([.3, .15])
    load, source = np.array([.2, 0., .5]), np.array([.7, -.1])
    actual = problem.solve(u, p, load, source, dt, tolerance=1e-10)
    exact = problem.solve(u, p, load, source, dt, monolithic=True)
    strain = B @ (actual.displacement - u)
    storage = M @ (actual.pressure - p)
    flux = dt * K @ actual.pressure
    supplied = dt * source
    balance = abs(sum(strain + storage + flux - supplied))
    denominator = sum(np.abs(v).sum() for v in (strain, storage, flux, supplied))
    return {
        "pressure_relative": float(np.linalg.norm(actual.pressure - exact.pressure) / np.linalg.norm(exact.pressure)),
        "displacement_relative": float(np.linalg.norm(actual.displacement - exact.displacement) / np.linalg.norm(exact.displacement)),
        "physical_fluid_residual": float(actual.fluid_residual),
        "physical_mechanical_residual": float(actual.mechanical_residual),
        "global_relative_mass": float(balance / denominator),
        "iterations": actual.iterations,
    }


def main():
    report = {
        "baseline_sha": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        "platform": platform.platform(), "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__, "threads": 1,
        "checks": {}, "release_gates": {
            "P10": "UNDETERMINED", "P11": "UNDETERMINED", "P12": "UNDETERMINED",
            "P13": "UNDETERMINED", "P14": "NOT_RUN",
        },
    }

    selected = sys.argv[2:]
    def run(name, function, limits, *args):
        if selected and not any(name.startswith(prefix) for prefix in selected):
            return
        start = time.perf_counter()
        try:
            values = function(*args)
            failures = {key: values[key] for key, limit in limits.items()
                        if not np.isfinite(values[key]) or values[key] > limit}
            entry = dict(metrics=values, limits=limits, failures=failures,
                         status="FAIL" if failures else "PASS")
        except Exception as exc:
            entry = dict(status="FAIL", exception=f"{type(exc).__name__}: {exc}")
        entry["seconds"] = time.perf_counter() - start
        report["checks"][name] = entry
        print(name, entry["status"], entry.get("exception", entry.get("failures")), flush=True)

    exact = dict(head_absolute=1e-8, pressure_absolute_kPa=9.81e-8, flux_absolute_m_s=1e-8,
                 boundary_residual=1e-8, net_boundary_flux_m3_s=4e-9, interface_flux_defect_m3_s=4e-9)
    with threadpool_limits(limits=1):
        for d in (2, 3):
            for n in (1, 2, 3):
                for case in ("gradient", "layered", "zero", "neumann"):
                    run(f"P10-{d}D-{n}-{case}", steady, exact, d, n, case)
            run(f"P11-{d}D-column", one_way,
                dict(pressure_error_kPa=9.81e-8, settlement_relative=.02,
                     effective_stress_relative=.03, total_stress_relative=.03, boundary_residual=1e-8), d)
            for storage in (.0, .003):
                for dt in (.1, 1., 10.):
                    run(f"P12-{d}D-S{storage}-dt{dt}", transient,
                        dict(head_absolute=.006, pressure_absolute_kPa=.06, flux_absolute_m_s=.0004,
                             boundary_residual=1e-8), d, storage, dt)
            for shift in (0., 0.01, 1., 10.):
                run(f"P12-{d}D-independent-volume-shift{shift}", transient_volume_oracle,
                    {"relative_action_error": 1e-8}, d, shift)
        for coupling in (0., .7):
            for dt in (.01, .1, 1.):
                for storage in (.0, .01):
                    run(f"P13-algebra-alpha{coupling}-dt{dt}-S{storage}", block_case,
                        dict(pressure_relative=1e-6, displacement_relative=1e-6,
                             physical_fluid_residual=1e-8, physical_mechanical_residual=1e-8,
                             global_relative_mass=1e-7), coupling, dt, storage)
        for alpha, dt, storage, conductivity, nu in (
                (0., 1., .001, .02, .3), (.7, 1., .001, .02, .3),
                (.7, .1, .0003, .002, .45)):
            run(f"P14-undrained-alpha{alpha}-dt{dt}-S{storage}", undrained_bem,
                dict(pressure_error_kPa=1e-5, strain_relative_error=.02,
                     monolithic_pressure_relative=1e-6, physical_residual=1e-8,
                     relative_mass_error=1e-7), alpha, dt, storage, conductivity, nu)
    report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    output = Path(sys.argv[1])
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(any(item["status"] != "PASS" for item in report["checks"].values()))


if __name__ == "__main__":
    sys.exit(main())
