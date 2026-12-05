"""Mixed-BC steady Darcy cube, constant triangular panels, same input for every backend."""

import json, sys, time
from pathlib import Path
import numpy as np
from generate_examples import region
from verify_hydro import peak_kib
from elasticbem import Mesh
from elasticbem.seepage import HydraulicRegion, solve_seepage


def cube_region(n):
    spec, faces = region("cube", 3, n=n, order=0)
    mesh = Mesh(spec["vertices"], spec["elements"], 3, 0)
    bc = {i: ("flux", 0.0) for i in range(mesh.ne)}
    for e in faces[0]:
        bc[e] = ("head", 1.0)
    for e in faces[1]:
        bc[e] = ("head", 2.0)
    return HydraulicRegion(mesh, 0.25, bc)


def run(n, backend):
    start = time.perf_counter()
    region_spec = cube_region(n)
    mesh = region_spec.mesh
    result = solve_seepage([region_spec], backend=backend)
    x = np.array([[0.3, 0.4, 0.6], [0.5, 0.5, 0.5], [0.7, 0.65, 0.35]])
    h, _, j = result.evaluate(0, x, backend=backend)
    metrics = dict(
        backend=backend,
        engine=getattr(result._operators[0], "fmm_engine", backend),
        n=n,
        panels=mesh.ne,
        seconds=time.perf_counter() - start,
        peak_KiB=peak_kib(),
        residual=result.residual,
        head=h.tolist(),
        flux=j.tolist(),
        max_head_error=float(max(abs(h - 1 - x[:, 0]))),
        max_flux_error=float(np.max(abs(j - [-0.25, 0.0, 0.0]))),
        net_outflow=result.net_boundary_flux[0],
    )
    assert metrics["residual"] < 1e-8
    return metrics


if __name__ == "__main__":
    Path(sys.argv[3]).write_text(
        json.dumps(run(int(sys.argv[2]), sys.argv[1]), indent=2) + "\n"
    )
