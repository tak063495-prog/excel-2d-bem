"""P1 Galerkin reference on the symmetry-reduced Terzaghi and Mandel intervals."""

import numpy as np
from scipy.linalg import solve


def first_step(plate, n):
    # Unit-length specimens with hydrostatic pressure subtracted.
    E, nu, alpha, S, k, load = (
        (10.0, 0.25, 0.85, 0.008, 0.05, 1.0)
        if plate
        else (30000.0, 0.3, 0.7, 0.001, 0.02 / 9.81, 20.0)
    )
    shear = E / (2 * (1 + nu))
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    H = lam + 2 * shear
    local = S + alpha**2 / H
    coupling = alpha * (1 - lam / H) if plate else alpha
    stiffness = H - lam**2 / H if plate else H
    nonlocal_storage = coupling**2 / stiffness if plate else 0.0
    initial = (coupling * load / stiffness) / (local + nonlocal_storage)
    dx = 1.0 / n
    mass = np.zeros((n + 1, n + 1))
    diffusion = np.zeros_like(mass)
    for i in range(n):
        sl = slice(i, i + 2)
        mass[sl, sl] += dx / 6 * np.array([[2.0, 1.0], [1.0, 2.0]])
        diffusion[sl, sl] += k / dx * np.array([[1.0, -1.0], [-1.0, 1.0]])
    weights = mass.sum(axis=1)
    storage = local * mass + nonlocal_storage * np.outer(weights, weights)
    rhs = initial * storage.sum(axis=1)
    p = np.zeros(n + 1)
    p[:-1] = solve((storage + 0.05 * diffusion)[:-1, :-1], rhs[:-1], assume_a="pos")
    settlement = (load - coupling * (weights @ p)) / stiffness
    return p[np.array([n // 4, n // 2, 3 * n // 4])], settlement
