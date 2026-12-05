"""Biot batch and boundary layer against independent scalar P17 quadrature."""

import json, sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from elasticbem.biot_kernel import BiotKernel, biot_batch
from elasticbem.hydraulic_fmm import biot_boundary_action
from elasticbem import Mesh
from generate_examples import region


def run(d):
    kernel = BiotKernel(d, 4.0, 5.0, 0.8, 0.1, 0.05, 0.2)
    rng = np.random.default_rng(43)
    x = rng.normal(size=(25, d)) * np.geomspace(1e-6, 10, 25)[:, None]
    err = 0.0
    for alpha, storage in ((0.8, 0.1), (0.0, 0.0), (0.0, 0.1)):
        k = BiotKernel(d, 4.0, 5.0, alpha, storage, 0.05, 0.2)
        G, grad = biot_batch(k, x)
        for i, delta in enumerate(x):
            for a, b in zip((G[i], grad[i]), k.evaluate(delta)):
                err = max(err, float(np.linalg.norm(a - b) / np.linalg.norm(b)))
    assert err < 1e-12, err
    spec, _ = region("box", d, n=8 if d == 2 else 3)
    mesh = Mesh(spec["vertices"], spec["elements"], d, 2)
    probes = rng.uniform(0.15, 0.85, size=(12, d))
    step = SimpleNamespace(mesh=mesh, kernel=kernel, order=12 if d == 2 else 5)
    reports = {}
    for label in ("single", "double"):
        shape = (len(mesh.x), d + 1)
        step.state = rng.normal(size=shape) if label == "double" else np.zeros(shape)
        step.loads = rng.normal(size=shape) if label == "single" else np.zeros(shape)
        field, stats = biot_boundary_action(step, probes, leaf=2, p=7 if d == 2 else 5)
        exact = np.zeros_like(field)
        for i, x in enumerate(probes):
            for e in range(mesh.ne):
                sl = slice(e * mesh.nfield, (e + 1) * mesh.nfield)
                s, w = mesh.integration_rule(e, x, order=step.order)
                y, j, n = mesh.geometry(e, s)
                N = mesh.shape(s)
                for pt, normal, wt, u, f in zip(
                    y, n, w * j, N @ step.state[sl], N @ step.loads[sl]
                ):
                    G, D = kernel.boundary(x - pt, normal)
                    exact[i] += wt * (G @ f - D @ u)
        errors = np.linalg.norm(field - exact, axis=0) / np.linalg.norm(exact, axis=0)
        assert stats["far_pairs"] and max(errors) < 1e-5, (stats, errors)
        reports[label] = dict(relative=errors.tolist(), far_pairs=stats["far_pairs"])
    return dict(batch_relative=err, layers=reports)


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(
        json.dumps({f"{d}D": run(d) for d in (2, 3)}, indent=2) + "\n"
    )
