"""Time history from independently assembled affine responses of the coupled BEM."""

import sys
import json
from scipy.optimize import brentq
from elasticbem.hydro_bem import HydroState
import numpy as np
from verify_hydro import region, wall, insulated, constant
from elasticbem.plastic_support import SupportCell
from elasticbem.seepage import HydraulicRegion
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.hydro_bem import FixedStressBEM


def build_problem(n, cells):
    k, S, alpha, F = 0.02, 0.001, 0.7, 20.0
    spec, faces = region("column", 2, n=n)
    spec["material"]["gamma"] = 9.81 * alpha
    spec["boundary_conditions"] = [
        dict(elements=faces[0], type=["u", "u"], values=[0.0, 0.0]),
        dict(elements=faces[1], type=["t", "t"], values=[-F, 0.0]),
        dict(elements=faces[2] + faces[3], type=["t", "u"], values=[0.0, 0.0]),
    ]
    mechanics = OneWayElasticity(
        dict(
            dimension=2,
            regions=[spec],
            solver=dict(backend="dense"),
            gravity_direction=[-1.0, 0.0],
        )
    )
    mat = mechanics.actions.regions[0]["mat"]
    mesh = mechanics.actions.regions[0]["mesh"]
    H = mat.lam + 2 * mat.mu
    bc = insulated(mesh)
    for panel in wall(mesh, 1.0):
        bc[panel] = ("pressure", 0.0)
    partition = [
        SupportCell(
            [[i / cells, 0], [(i + 1) / cells, 0], [(i + 1) / cells, 1], [i / cells, 1]]
        )
        for i in range(cells)
    ]
    problem = FixedStressBEM(
        mechanics,
        [HydraulicRegion(mesh, k, bc)],
        (),
        [partition],
        [S],
        [alpha],
        vertical=[1.0, 0.0],
    )
    return problem, faces, F


def run(n, cells, dt, trace_path=None):
    problem, faces, F = build_problem(n, cells)
    k = problem.regions[0].conductivity
    S, alpha = problem.storage[0], problem.alpha[0]
    region = problem.mechanics.actions.regions[0]
    mesh, mat = region["mesh"], region["mat"]
    H = mat.lam + 2 * mat.mu
    nodes = np.concatenate([c.points for c in problem.cells[0]])
    hydro = 9.81 * (1 - nodes[:, 0])
    zero = np.zeros(problem.n)
    modes = np.eye(problem.n)

    # Reference pressure/strain and boundary displacement are extracted from actual BEM solves.
    def solid(p):
        e, r = problem._mechanical(p)
        top = np.concatenate(
            [
                r.displacement[0][j * mesh.nfield : (j + 1) * mesh.nfield, 0]
                for j in faces[1]
            ]
        )
        return e, -top.mean()

    base_e, base_u = solid(hydro)
    zero_e, zero_u = solid(zero)
    columns = [solid(v) for v in modes]
    E = np.column_stack([e - zero_e for e, u in columns])
    U = np.array([u - zero_u for e, u in columns])

    def fluid(p):
        h, r = problem._fluid(hydro + p, zero, zero, [0.0], dt, np.zeros(1))
        return h - hydro, r.net_boundary_flux[0]

    p_ref, q_ref = fluid(zero)
    columns = [fluid(v) for v in modes]
    A = np.column_stack([p - p_ref for p, q in columns])
    Q = np.array([q - q_ref for p, q in columns])

    # The fixed-stress iteration needs the shifted fluid response to the
    # iterate alone. Assemble that operator separately from the physical block.
    def shifted_iterate(v):
        return problem._fluid(zero, zero, v, [0.0], dt, problem.L)[0]

    shifted_origin = shifted_iterate(zero)
    stabilization = np.column_stack(
        [shifted_iterate(v) - shifted_origin for v in modes]
    )
    weights = np.concatenate(
        [np.array([c.integral(v) for v in np.eye(3)]) for c in problem.cells[0]]
    )
    initial = alpha * F / (H * S + alpha**2)
    p = np.full(problem.n, initial)
    e = np.full(problem.n, -F / (H + alpha**2 / S))
    rate = k / (9.81 * (S + alpha**2 / H))
    modes = (np.arange(1000) + 0.5) * np.pi
    qsum = 0.0
    records = []
    history_square = np.zeros((3, 2))
    degrees = [0.0]
    fixed_pressure = fixed_displacement = fixed_residual = fixed_mass = 0.0
    probe_steps = {1, max(1, round(0.2 / (rate * dt)))}

    lhs = np.eye(problem.n) + alpha / S * A @ E
    previous_fixed = p.copy()
    previous_strain = e.copy()
    fixed_iterations = 0
    fixed_mass_history = fixed_root_history = fixed_u_history = (
        fixed_residual_history
    ) = 0.0
    trace = []
    for j in range(1, 1 + int(np.ceil(1.25 / (rate * dt)))):
        newp = np.linalg.solve(lhs, p_ref + A @ (p + alpha / S * (e - base_e)))
        newe = base_e + E @ newp
        iterate = previous_fixed
        for iteration in range(1, 101):
            strain = base_e + E @ iterate
            forcing = previous_fixed + alpha / S * (previous_strain - strain)
            audited = p_ref + A @ forcing
            residual = np.linalg.norm(iterate - audited) / max(
                1e-8, np.linalg.norm(iterate)
            )
            flux = q_ref + Q @ forcing
            terms = np.array(
                [
                    S * (weights @ (iterate - previous_fixed)),
                    alpha * (weights @ (strain - previous_strain)),
                    dt * flux,
                ]
            )
            ledger = abs(terms.sum()) / max(1e-9, sum(abs(terms)))
            if residual <= 1e-10 and ledger <= 1e-7:
                break
            iterate = audited + stabilization @ (iterate - audited)
        else:
            raise RuntimeError(
                "Fixed-stress time history failed residual or mass acceptance"
            )
        fixed_mass_history = max(fixed_mass_history, ledger)
        fixed_residual_history = max(fixed_residual_history, residual)
        fixed_root_history = max(
            fixed_root_history, np.linalg.norm(iterate - newp) / np.linalg.norm(newp)
        )
        fixed_u_history = max(
            fixed_u_history, abs(U @ (iterate - newp)) / abs(base_u + U @ newp)
        )
        fixed_iterations = max(fixed_iterations, iteration)
        previous_fixed, previous_strain = iterate, strain
        q = q_ref + Q @ (p + alpha / S * (e - newe))
        qsum += dt * q
        parts = np.array(
            [S * weights @ (newp - p), alpha * weights @ (newe - e), dt * q]
        )
        mass = abs(parts.sum()) / max(1e-9, sum(abs(parts)))
        t = j * dt
        decay = np.exp(-rate * t * modes**2)
        exact_avg = initial * np.sum(2 * decay / modes**2)
        exact = (
            initial
            * np.cos(np.outer(nodes[:, 0], modes))
            @ (2 * (-1.0) ** np.arange(len(modes)) * decay / modes)
        )
        exact_drainage = (S + alpha**2 / H) * (initial - exact_avg)
        settlement = base_u + U @ newp
        exact_settlement = (F - alpha * exact_avg) / H
        if j in probe_steps:
            step = problem.advance(HydroState(tuple(hydro + p), tuple(e)), [0.0], dt)
            fixed_pressure = max(
                fixed_pressure,
                np.linalg.norm(step.state.pressure - hydro - newp)
                / np.linalg.norm(newp),
            )
            traced = np.concatenate(
                [
                    step.mechanics.displacement[0][
                        panel * mesh.nfield : (panel + 1) * mesh.nfield, 0
                    ]
                    for panel in faces[1]
                ]
            )
            fixed_displacement = max(
                fixed_displacement, abs(-traced.mean() - settlement) / abs(settlement)
            )
            fixed_mass = max(fixed_mass, step.global_relative_mass_error)
            fixed_residual = max(
                fixed_residual,
                step.iterations[-1],
                step.mechanics.boundary_residual,
                step.fluid.residual,
            )
        history_square += [
            [np.sum((newp - exact) ** 2), np.sum(exact**2)],
            [(qsum - exact_drainage) ** 2, exact_drainage**2],
            [(settlement - exact_settlement) ** 2, exact_settlement**2],
        ]
        degrees.append((settlement - (F - alpha * initial) / H) / (alpha * initial / H))
        records.append(
            [
                t,
                mass,
                np.linalg.norm(newp - exact) / max(np.linalg.norm(exact), 1e-12),
                abs(qsum - exact_drainage) / exact_drainage,
                abs(settlement - exact_settlement) / exact_settlement,
            ]
        )
        if trace_path:
            trace.append(
                (
                    t,
                    weights @ newp,
                    exact_avg,
                    settlement,
                    exact_settlement,
                    qsum,
                    exact_drainage,
                    parts[0],
                    parts[1],
                    parts[2],
                    mass,
                    ledger,
                    residual,
                    iteration,
                )
            )
        p, e = newp, newe
    if trace_path:
        np.savez_compressed(
            trace_path,
            columns=np.array(
                [
                    "time_s",
                    "mean_excess_pressure_kPa",
                    "reference_mean_pressure_kPa",
                    "settlement_m",
                    "reference_settlement_m",
                    "cumulative_drainage_m2",
                    "reference_drainage_m2",
                    "storage_m2",
                    "strain_m2",
                    "increment_drainage_m2",
                    "monolithic_mass_relative",
                    "fixed_stress_mass_relative",
                    "fixed_stress_residual",
                    "fixed_stress_iterations",
                ]
            ),
            values=np.array(trace),
        )
    r = np.array(records)

    def theory(t):
        return 1 - np.sum(2 * np.exp(-rate * t * modes**2) / modes**2)

    crossing = {}
    for degree in (0.5, 0.9):
        tref = brentq(lambda t: theory(t) - degree, 0, 2 / rate)
        actual = np.interp(degree, degrees, dt * np.arange(len(degrees)))
        crossing[str(degree)] = dict(
            actual=actual, reference=tref, relative_error=abs(actual / tref - 1)
        )
    reporting_interval = 0.02
    stride = round(reporting_interval / dt)
    if stride < 1 or not np.isclose(stride * dt, reporting_interval):
        raise ValueError("Time step must divide the prescribed .02 s output interval")
    output = r[stride - 1 :: stride]
    return dict(
        fixed_history_mass=fixed_mass_history,
        fixed_history_residual=fixed_residual_history,
        fixed_history_pressure_difference=fixed_root_history,
        fixed_history_settlement_difference=fixed_u_history,
        fixed_history_max_iterations=fixed_iterations,
        reporting_interval=reporting_interval,
        max_reported_pressure=output[:, 2].max(),
        max_reported_drainage=output[:, 3].max(),
        max_reported_settlement=output[:, 4].max(),
        divisions=n,
        supports=cells,
        dt=dt,
        steps=len(records),
        max_mass=float(r[:, 1].max()),
        first_step_drainage_relative=r[0, 3],
        max_pointwise_in_time_relative=r[:, 2:].max(axis=0).tolist(),
        history_relative_l2=dict(
            zip(
                ("pressure", "drainage", "settlement"),
                np.sqrt(history_square[:, 0] / history_square[:, 1]),
            )
        ),
        final_settlement_relative=r[-1, 4],
        consolidation_times=crossing,
        fixed_stress_probe_steps=sorted(probe_steps),
        fixed_pressure_difference=fixed_pressure,
        fixed_settlement_difference=fixed_displacement,
        fixed_residual=fixed_residual,
        fixed_mass=fixed_mass,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), *sys.argv[4:]),
            indent=2,
        )
    )
