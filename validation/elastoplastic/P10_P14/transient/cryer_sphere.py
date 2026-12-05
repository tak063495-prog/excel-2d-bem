"""Spherical BEM compared with the independent Biot eigenfunction expansion."""

import json
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre
from elasticbem.spherical_diffusion import DrainedSphere


def run(divisions, dt, trace_path=None):
    E, nu, alpha, storage, D, load = 10.0, 0.25, 0.85, 0.008, 0.05, 1.0
    bulk, mu = E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu))
    sphere = DrainedSphere(1.0, divisions, dt, D, storage, alpha, bulk, mu)
    initial = sphere.initial_pressure(load)
    p = initial.copy()
    longitudinal = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    local = storage + alpha**2 / longitudinal
    nonlocal_s = alpha**2 * (1 / bulk - 1 / longitudinal)
    initial_reference = alpha * load / (bulk * storage + alpha**2)

    def equation(b):
        return 3 * nonlocal_s * (np.sin(b) - b * np.cos(b)) - (
            local + nonlocal_s
        ) * b * b * np.sin(b)

    ends = np.arange(321) * np.pi / 2
    ends[0] = 1e-3
    modes = np.array(
        [
            brentq(equation, a, b)
            for a, b in zip(ends, ends[1:])
            if equation(a) * equation(b) < 0
        ]
    )

    def shapes(r):
        return np.sinc(np.outer(r, modes) / np.pi) - np.sinc(modes / np.pi)

    nodes, weights = roots_legendre(512)
    r = (nodes + 1) / 2
    w = weights * 1.5 * r * r
    mean = w @ shapes(r)
    coefficient = (
        initial_reference
        * (local + nonlocal_s)
        * mean
        / (local * (w @ shapes(r) ** 2) + nonlocal_s * mean**2)
    )
    center = shapes([0])[0]

    def decay(t):
        return coefficient * np.exp(-D * t * modes**2 / local)

    reference_time = minimize_scalar(
        lambda t: -center @ decay(t),
        bounds=(0.001, 0.5),
        method="bounded",
        options={"xatol": 1e-12},
    ).x
    probes = np.array([0.25, 0.5, 0.75, 1.0])
    displacement, load_response = sphere.displacement_operator(probes)
    modal_displacement = []
    for radius in probes:
        x = radius * modes
        weighted_mean = 3 * (np.sin(x) - x * np.cos(x)) / x**3 - np.sinc(modes / np.pi)
        modal_displacement.append(
            alpha
            * radius
            / (3 * longitudinal)
            * (weighted_mean + 4 * mu / (3 * bulk) * mean)
        )
    modal_displacement = np.array(modal_displacement)
    spatial_modes = shapes(sphere.grid)
    initial_reference = alpha * load / (bulk * storage + alpha**2)
    history = []
    trace = []
    for j in range(1, 1 + int(np.ceil(1 / dt))):
        p, flow, ledger = sphere.advance(p)
        t = j * dt
        modal = decay(t)
        exact = spatial_modes @ modal
        exact_u = modal_displacement @ modal - probes * load / (3 * bulk)
        actual_u = displacement @ p + load_response * load
        settlement = (load - alpha * (mean @ modal)) / (3 * bulk)
        if trace_path:
            trace.append(
                (
                    t,
                    p[0],
                    exact[0],
                    sphere.settlement(p, load),
                    settlement,
                    flow,
                    ledger["storage"],
                    ledger["outflow"],
                    ledger["residual"],
                    ledger["relative"],
                    *actual_u,
                    *exact_u,
                )
            )
        history.append(
            [
                t,
                p[0],
                np.linalg.norm(p - exact) / max(np.linalg.norm(exact), 1e-10),
                abs(sphere.settlement(p, load) / settlement - 1),
                ledger["relative"],
                np.linalg.norm(actual_u - exact_u) / np.linalg.norm(exact_u),
            ]
        )
    if trace_path:
        columns = [
            "time_s",
            "center_pressure_kPa",
            "reference_pressure_kPa",
            "settlement_m",
            "reference_settlement_m",
            "outflow_m3_s",
            "combined_storage_m3",
            "increment_outflow_m3",
            "mass_residual_m3",
            "mass_relative",
        ]
        columns += [
            f"{kind}_u_r{r:g}_m" for kind in ("computed", "reference") for r in probes
        ]
        np.savez_compressed(
            trace_path, columns=np.array(columns), values=np.array(trace)
        )
    h = np.array(history)
    peak = h[h[:, 1].argmax()]
    exact_peak = center @ decay(reference_time)
    return dict(
        divisions=divisions,
        dt=dt,
        max_mass=h[:, 4].max(),
        initial_pressure_relative=abs(initial[0] / initial_reference - 1),
        displacement_relative=h[:, 5].max(),
        max_pressure_error=h[:, 2].max(),
        max_settlement_error=h[:, 3].max(),
        final_settlement_error=h[-1, 3],
        initial_pressure=initial[0],
        peak_pressure=peak[1],
        reference_peak=exact_peak,
        peak_time=peak[0],
        reference_time=reference_time,
        peak_error=abs(peak[1] / exact_peak - 1),
        peak_time_error=abs(peak[0] / reference_time - 1),
    )


if __name__ == "__main__":
    print(
        json.dumps(run(int(sys.argv[1]), float(sys.argv[2]), *sys.argv[3:]), indent=2)
    )
