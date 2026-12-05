"""Solve the same steady unit-square problem and record field errors and peak RSS."""

import json, sys, time
from pathlib import Path
import numpy as np
from elasticbem import Mesh
from elasticbem.seepage import HydraulicRegion, solve_seepage
from generate_examples import region


def peak_kib():
    if sys.platform == "win32":
        import psutil

        return psutil.Process().memory_info().peak_wset / 1024
    import resource

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 1024 if sys.platform == "darwin" else rss


def run(backend, n):
    start = time.perf_counter()
    x = np.array([[0.1, 0.25], [0.4, 0.5], [0.8, 0.75]])
    if backend == "fem":
        from fem_column import solve

        h, j, net = solve(n, x)
        p = 9.81 * (h - x[:, 1])
        residual = None
    else:
        spec, faces = region("column", 2, n=n)
        mesh = Mesh(spec["vertices"], spec["elements"], 2, 2)
        bc = {e: ("flux", 0.0) for e in range(mesh.ne)}
        for p in faces[0]:
            bc[p] = ("head", 1.0)
        for p in faces[1]:
            bc[p] = ("head", 2.0)
        result = solve_seepage([HydraulicRegion(mesh, 0.25, bc)], backend=backend)
        h, p, j = result.evaluate(0, x, backend=backend)
        residual = result.residual
        net = result.net_boundary_flux[0]
    errors = [np.max(abs(h - (1 + x[:, 0]))), np.max(abs(j - [-0.25, 0.0])), abs(net)]
    assert max(errors) < 1e-7, (errors, residual)
    return dict(
        backend=backend,
        boundary_segments=4 * n,
        errors=errors,
        residual=residual,
        pressure=p.tolist(),
        seconds=time.perf_counter() - start,
        peak_rss_KiB=peak_kib(),
    )


if __name__ == "__main__":
    report = run(sys.argv[1], int(sys.argv[2]))
    Path(sys.argv[3]).write_text(json.dumps(report, indent=2) + "\n")
