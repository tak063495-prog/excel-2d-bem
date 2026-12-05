"""Same mesh and BCs, distinct time-step-dependent screened collocation operators."""

import json, sys
from pathlib import Path
import numpy as np
from verify_hydro import box, wall, insulated
from elasticbem.seepage import HydraulicRegion, solve_seepage


def run():
    mesh = box(2, 10)
    k, storage = 0.7, 0.03
    states = []
    for dt in (0.05, 0.2):
        rate = storage / dt
        mu = np.sqrt(rate / k)
        bc = insulated(mesh)
        for e in wall(mesh, 0.0):
            bc[e] = ("head", 1.0)
        for e in wall(mesh, 1.0):
            bc[e] = ("head", np.cosh(mu))
        region = HydraulicRegion(mesh, k, bc, storage_rate=rate)
        x = np.array([[0.12, 0.21], [0.48, 0.65], [0.89, 0.32]])
        dense = solve_seepage([region])
        fmm = solve_seepage([region], backend="fmm")
        exact = np.cosh(mu * x[:, 0])
        flow = np.column_stack((-k * mu * np.sinh(mu * x[:, 0]), np.zeros(len(x))))
        h, p, j = fmm.evaluate(0, x, backend="fmm")
        _, p0, _ = dense.evaluate(0, x)
        errors = dict(
            pressure_dense=float(max(abs(p - p0))),
            head_exact=float(max(abs(h - exact))),
            flux_exact=float(np.max(abs(j - flow))),
            boundary_residual=fmm.residual,
        )
        assert max(errors.values()) < 1e-5 and fmm.residual < 1e-8, errors
        states.append(dict(dt=dt, **errors))
    return states


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(run(), indent=2) + "\n")
