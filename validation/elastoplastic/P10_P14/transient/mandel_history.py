"""Time history from independently assembled affine responses of the coupled BEM."""

import sys
import json
import numpy as np
from verify_hydro import region, wall, insulated, constant
from elasticbem.plastic_support import SupportCell
from elasticbem.seepage import HydraulicRegion
from elasticbem.poroelastic import LoadControlledPlate
from elasticbem.hydro_bem import FixedStressBEM


def build_problem(n, cells):
    k, S, alpha, F = 0.05 * 9.81, 0.008, 0.85, 1.0
    spec, faces = region("quarter", 2, n=n, E=10.0, nu=0.25)
    spec["material"]["gamma"] = alpha * 9.81
    bc_solid = [
        dict(elements=faces[0], type=["u", "t"], values=[0.0, 0.0]),
        dict(elements=faces[2] + faces[3], type=["t", "u"], values=[0.0, 0.0]),
    ]
    from elasticbem import Mesh

    mesh = Mesh(spec["vertices"], spec["elements"], 2, 2)
    for panel in faces[1]:
        z = mesh.x[panel * mesh.nfield : (panel + 1) * mesh.nfield, 1]
        bc_solid.append(
            dict(
                elements=[panel],
                type=["t", "t"],
                values=np.c_[-alpha * 9.81 * (1 - z), np.zeros(len(z))].tolist(),
            )
        )
    spec["boundary_conditions"] = bc_solid
    model = dict(
        dimension=2,
        regions=[spec],
        solver=dict(backend="dense"),
        gravity_direction=[0.0, -1.0],
    )
    mechanics = LoadControlledPlate(model, 0, faces[3], 1, -F)
    mat = mechanics.actions.regions[0]["mat"]
    mesh = mechanics.actions.regions[0]["mesh"]
    H = mat.lam + 2 * mat.mu
    bc = insulated(mesh)
    for panel in faces[1]:
        bc[panel] = ("head", 1.0)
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
        vertical=[0.0, 1.0],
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
    hydro = 9.81 * (1 - nodes[:, 1])
    zero = np.zeros(problem.n)
    modes = np.eye(problem.n)

    # Reference pressure/strain and boundary displacement are extracted from actual BEM solves.
    def solid(p):
        e, r = problem._mechanical(p)
        top = np.concatenate(
            [
                r.displacement[0][j * mesh.nfield : (j + 1) * mesh.nfield, 1]
                for j in faces[3]
            ]
        )
        side = np.concatenate(
            [
                r.displacement[0][j * mesh.nfield : (j + 1) * mesh.nfield, 0]
                for j in faces[1]
            ]
        )
        return e, np.array([-top.mean(), side.mean()])

    base_e, base_u = solid(hydro)
    zero_e, zero_u = solid(zero)
    columns = [solid(v) for v in modes]
    E = np.column_stack([e - zero_e for e, u in columns])
    U = np.array([u - zero_u for e, u in columns]).T

    def fluid(p):
        h, r = problem._fluid(hydro + p, zero, zero, [0.0], dt, np.zeros(1))
        return h - hydro, r.net_boundary_flux[0]

    p_ref, q_ref = fluid(zero)
    columns = [fluid(v) for v in modes]
    A = np.column_stack([p - p_ref for p, q in columns])
    Q = np.array([q - q_ref for p, q in columns])
    weights = np.concatenate(
        [np.array([c.integral(v) for v in np.eye(3)]) for c in problem.cells[0]]
    )
    c = alpha * (1 - mat.lam / H)
    C = H - mat.lam**2 / H
    local = S + alpha**2 / H
    nonlocal_storage = c * c / C
    initial = c * F / (C * (local + nonlocal_storage))
    p = np.full(problem.n, initial)
    e = np.full(problem.n, -S * initial / alpha)
    from scipy.optimize import brentq, minimize_scalar
    from scipy.special import roots_legendre

    def eigen(x):
        return nonlocal_storage * np.sin(x) - (local + nonlocal_storage) * x * np.cos(x)

    modes = np.array(
        [brentq(eigen, max(i * np.pi, 1e-6), i * np.pi + np.pi / 2) for i in range(50)]
    )
    g, w = roots_legendre(200)
    g = (g + 1) / 2
    w = w / 2
    shape = lambda x: np.cos(np.outer(x, modes)) - np.cos(modes)
    mean = w @ shape(g)
    coef = (
        initial
        * (local + nonlocal_storage)
        * mean
        / (local * (w @ (shape(g) ** 2)) + nonlocal_storage * mean**2)
    )
    records = []
    trace = []
    lhs = np.eye(problem.n) + alpha / S * A @ E
    for j in range(1, 1 + int(np.ceil(0.5 / dt))):
        newp = np.linalg.solve(lhs, p_ref + A @ (p + alpha / S * (e - base_e)))
        newe = base_e + E @ newp
        q = q_ref + Q @ (p + alpha / S * (e - newe))
        parts = np.array(
            [S * weights @ (newp - p), alpha * weights @ (newe - e), dt * q]
        )
        mass = abs(parts.sum()) / max(1e-9, sum(abs(parts)))
        t = j * dt
        decay = coef * np.exp(-k / (9.81 * local) * t * modes**2)
        exact = shape(nodes[:, 0]) @ decay
        # Probe on x=.01 inside the first support, away from support faces.
        probe = np.array([[0.01, 0.5]])
        traced = problem.cells[0][0].interpolate(newp[:3])(probe)[0]
        exact_probe = (shape(probe[:, 0]) @ decay)[0]
        settlement, lateral = base_u + U @ newp
        exact_settlement = (F - c * (mean @ decay)) / C
        exact_lateral = (alpha * (mean @ decay) + mat.lam * exact_settlement) / H
        records.append(
            [
                t,
                mass,
                np.linalg.norm(newp - exact) / max(np.linalg.norm(exact), 1e-12),
                abs(settlement - exact_settlement) / exact_settlement,
                traced,
                exact_probe,
                abs(lateral / exact_lateral - 1),
            ]
        )
        if trace_path:
            trace.append(
                (
                    t,
                    traced,
                    exact_probe,
                    settlement,
                    exact_settlement,
                    lateral,
                    exact_lateral,
                    parts[0],
                    parts[1],
                    parts[2],
                    mass,
                )
            )
        p, e = newp, newe
    if trace_path:
        np.savez_compressed(
            trace_path,
            columns=np.array(
                [
                    "time_s",
                    "probe_pressure_kPa",
                    "reference_pressure_kPa",
                    "settlement_m",
                    "reference_settlement_m",
                    "lateral_displacement_m",
                    "reference_lateral_m",
                    "storage_m2",
                    "strain_m2",
                    "increment_drainage_m2",
                    "mass_relative",
                ]
            ),
            values=np.array(trace),
        )
    r = np.array(records)
    peak = r[r[:, 4].argmax()]
    pressure_probe = shape(np.array([0.01]))[0]

    def center_pressure(t):
        return pressure_probe @ (coef * np.exp(-k / (9.81 * local) * t * modes**2))

    ref_time = minimize_scalar(
        lambda t: -center_pressure(t),
        bounds=(0.015, 0.35),
        method="bounded",
        options={"xatol": 1e-12},
    ).x
    ref_peak = center_pressure(ref_time)
    result = dict(
        initial_pressure_error=abs(
            initial / (alpha * F / (2 * (S * (mat.lam + mat.mu) + alpha**2))) - 1
        ),
        max_lateral_error=r[:, 6].max(),
        divisions=n,
        supports=cells,
        dt=dt,
        steps=len(records),
        max_mass=r[:, 1].max(),
        max_pressure_error=r[:, 2].max(),
        max_settlement_error=r[:, 3].max(),
        final_settlement_error=r[-1, 3],
        initial_pressure=initial,
        peak_pressure=peak[4],
        peak_reference=ref_peak,
        peak_time=peak[0],
        peak_time_reference=ref_time,
        peak_pressure_relative=abs(peak[4] / ref_peak - 1),
        peak_time_relative=abs(peak[0] / ref_time - 1),
    )
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), *sys.argv[4:]),
            indent=2,
        )
    )
