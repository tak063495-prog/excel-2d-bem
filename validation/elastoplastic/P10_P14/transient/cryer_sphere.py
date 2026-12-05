"""Spherical BEM compared with the independent Biot eigenfunction expansion."""

import json
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre
from elasticbem.spherical_diffusion import DrainedSphere


def run(divisions, dt):
    E, nu, alpha, storage, D, load = 10.0, 0.25, 0.85, 0.008, 0.05, 1.0
    bulk, mu = E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu))
    sphere = DrainedSphere(1.0, divisions, dt, D, storage, alpha, bulk, mu)
    initial = sphere.initial_pressure(load)
    p = initial.copy()
    local, nonlocal_s = sphere.local, sphere.nonlocal_storage

    def equation(b):
        return 3 * nonlocal_s * (np.sin(b) - b * np.cos(b)) - (
            local + nonlocal_s
        ) * b * b * np.sin(b)

    ends = np.arange(161) * np.pi / 2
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

    nodes, weights = roots_legendre(256)
    r = (nodes + 1) / 2
    w = weights * 1.5 * r * r
    mean = w @ shapes(r)
    coefficient = (
        initial[0]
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
    history = []
    for j in range(1, 1 + int(np.ceil(1 / dt))):
        p, flow, ledger = sphere.advance(p)
        t = j * dt
        modal = decay(t)
        exact = shapes(sphere.grid) @ modal
        settlement = (load - alpha * (mean @ modal)) / (3 * bulk)
        history.append(
            [
                t,
                p[0],
                np.linalg.norm(p - exact) / max(np.linalg.norm(exact), 1e-10),
                abs(sphere.settlement(p, load) / settlement - 1),
                ledger["relative"],
            ]
        )
    h = np.array(history)
    peak = h[h[:, 1].argmax()]
    exact_peak = center @ decay(reference_time)
    return dict(
        divisions=divisions,
        dt=dt,
        max_mass=h[:, 4].max(),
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
    print(json.dumps(run(int(sys.argv[1]), float(sys.argv[2])), indent=2))
