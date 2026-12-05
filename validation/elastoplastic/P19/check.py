"""Compare each interior boundary layer and derivative to assembled Dense rows."""

import json
import sys
from pathlib import Path
from time import perf_counter
import numpy as np
from elasticbem import Mesh
from elasticbem.hydraulic_fmm import boundary_action
from elasticbem.seepage import HydraulicRegion, _RegionOperator
from generate_examples import region


def run(d, shift):
    spec, _ = region("body", d, n=12 if d == 2 else 3)
    mesh = Mesh(spec["vertices"], spec["elements"], d, 2)
    op = _RegionOperator(HydraulicRegion(mesh, 1.0, {}, storage_rate=shift**2))
    rng = np.random.default_rng(718)
    x = rng.uniform(0.1, 0.9, (48, d)) - op.origin
    h, j = rng.normal(size=(2, len(mesh.x)))
    t = perf_counter()
    D, S = op.boundary_rows(x)
    dD, dS = op.boundary_rows(x, gradient=True)
    dense_time = perf_counter() - t
    runs = {}
    for name, v, w, A, B in [("double", h, j * 0, D, dD), ("single", h * 0, j, S, dS)]:
        density = v if name == "double" else w
        exact = np.column_stack([A @ density, np.einsum("tnd,n->td", B, density)])
        t = perf_counter()
        approx, stats = boundary_action(op, x, v, w, leaf=2)
        elapsed = perf_counter() - t
        error = np.linalg.norm(approx - exact, axis=0) / np.linalg.norm(exact, axis=0)
        runs[name] = dict(
            relative=error.tolist(), seconds=elapsed, far_pairs=stats["far_pairs"]
        )
        print(d, shift, name, runs[name], flush=True)
        assert stats["far_pairs"] and max(error) < 1e-5
    return dict(
        dimension=d, shift=shift, dense_assembly_seconds=dense_time, layers=runs
    )


def check_collocation():
    """Check independent single/double actions, shifted jump and M2L fallback."""
    from elasticbem.hydraulic_fmm import HydraulicCollocation

    spec, _ = region("cube", 3, n=3, order=0)
    mesh = Mesh(spec["vertices"], spec["elements"], 3, 0)
    density = np.random.default_rng(193).normal(size=len(mesh.x))
    zero = np.zeros_like(density)
    for rate in (0.0, 4.0):
        op = _RegionOperator(HydraulicRegion(mesh, 1.0, {}, storage_rate=rate))
        D, S = op.boundary_rows(op.mesh.x, collocate=True)
        for budget in (0, 64 * 1024**2):
            layer = HydraulicCollocation(op, cache_bytes=budget)
            assert bool(layer.projected) == bool(budget) and layer.plan.far
            for numerical, direct in [
                (layer.apply(density, zero), D @ density),
                (layer.apply(zero, density), S @ density),
            ]:
                assert np.linalg.norm(numerical - direct) < 1e-5 * np.linalg.norm(
                    direct
                )


if __name__ == "__main__":
    check_collocation()
    Path(sys.argv[1]).write_text(
        json.dumps([run(d, s) for d in (2, 3) for s in (0.0, 2.0)], indent=2) + "\n"
    )
