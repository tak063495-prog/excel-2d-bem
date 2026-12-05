"""First backward-Euler step on the inherited Terzaghi and Mandel geometries."""

from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from elasticbem.biot_domain import BiotDomainStep

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "P10_P14" / "transient"))
import mandel_history
import terzaghi_history


def drainage_step(plate, panels=2, *, backend="dense", fields=False):
    build = mandel_history.build_problem if plate else terzaghi_history.build_problem
    model, faces, load = build(panels, 1)
    alpha, storage = model.alpha[0], model.storage[0]
    mat = model.mechanics.actions.regions[0]["mat"]
    H = mat.lam + 2 * mat.mu
    local = storage + alpha**2 / H
    dt = 0.05
    diffusivity = model.regions[0].conductivity / (model.gamma_w * local)
    x = np.array([0.25, 0.5, 0.75])
    if plate:
        c = alpha * (1 - mat.lam / H)
        C = H - mat.lam**2 / H
        nonlocal_storage = c**2 / C
        initial = c * load / (C * (local + nonlocal_storage))

        def eigen(v):
            return nonlocal_storage * np.sin(v) - (
                local + nonlocal_storage
            ) * v * np.cos(v)

        modes = np.array(
            [brentq(eigen, max(1e-8, i * np.pi), (i + 0.5) * np.pi) for i in range(100)]
        )
        mean = np.sinc(modes / np.pi) - np.cos(modes)
        norm = (
            0.5
            + 0.5 * np.sinc(2 * modes / np.pi)
            - 2 * np.cos(modes) * np.sinc(modes / np.pi)
            + np.cos(modes) ** 2
        )
        coef = (
            initial
            * (local + nonlocal_storage)
            * mean
            / (local * norm + nonlocal_storage * mean**2)
        )
        decay = coef / (1 + dt * diffusivity * modes**2)
        exact = (np.cos(np.outer(x, modes)) - np.cos(modes)) @ decay
    else:
        initial = alpha * load / (H * storage + alpha**2)
        length = np.sqrt(dt * diffusivity)
        exact = initial * (1 - np.cosh(x / length) / np.cosh(1 / length))
    axis = 1 if plate else 0

    def hydro(points):
        return model.gamma_w * (1 - points[:, axis])

    old = model.state_from_fields(
        [lambda pts: hydro(pts) + initial],
        [lambda pts: np.full(len(pts), -storage * initial / alpha)],
    )
    direct = BiotDomainStep(model, old, [0.0], dt, order=14, backend=backend)
    probes = np.column_stack((x, np.full_like(x, 0.5)))
    excess = direct.evaluate(probes, backend=backend)[:, 2] - hydro(probes)
    metrics = dict(
        relative_pressure=float(max(abs(excess - exact)) / initial),
        boundary_residual=float(direct.residual),
    )
    if plate:
        settlement = (load - c * mean @ decay) / C
        weights = model.mechanics.weights
        observed = -np.average(direct.state[:, 1], weights=weights)
        metrics["relative_settlement"] = float(abs(observed / settlement - 1))
        metrics["resultant_error"] = float(abs(weights @ direct.loads[:, 1] + load))
    if max(metrics.values()) > 0.02:
        raise AssertionError(metrics)
    if fields:
        if not plate:
            mesh = model.regions[0].mesh
            ids = np.concatenate(
                [np.arange(e * mesh.nfield, (e + 1) * mesh.nfield) for e in faces[1]]
            )
            observed = -direct.state[ids, 0].mean()
        return metrics, excess, float(observed)
    return metrics
