"""Check the native FMM solution and direct audit against original Dense rows."""

import json
from pathlib import Path
import sys
import numpy as np
from fmm3dpy import lfmm3d
from elasticbem.darcy_laplace3d import LaplacePanels
from elasticbem.seepage import solve_seepage
from darcy3d import cube_region


def check(n):
    region = cube_region(n)
    dense, fmm = (solve_seepage([region], backend=m) for m in ("dense", "fmm"))
    op = fmm._operators[0]
    assert op.fmm_engine == "fmm3d_laplace"
    D, S = op.boundary_rows(op.mesh.x, collocate=True)
    h, j = fmm.head[0], fmm.flux[0]
    dh, dj = D @ h, S @ (j / op.k)
    residual = np.max(abs(dh + dj)) / max(1.0, np.max(abs(dh)), np.max(abs(dj)))
    assert residual <= 1e-8
    for actual, reference in ((h, dense.head[0]), (j, dense.flux[0])):
        np.testing.assert_allclose(actual, reference, atol=1e-7, rtol=1e-6)
    rng = np.random.default_rng(581)
    u, v = rng.normal(size=(2, len(h)))
    layer = LaplacePanels(op, lfmm3d)
    direct_d, direct_s = layer.audit(u, v)
    np.testing.assert_allclose(direct_d, D @ u, atol=2e-12, rtol=2e-12)
    np.testing.assert_allclose(direct_s, S @ (v / op.k), atol=2e-12, rtol=2e-12)
    single = layer.apply(u * 0, v)
    double = layer.apply(u, v * 0)
    errors = [
        np.linalg.norm(a - b) / np.linalg.norm(b)
        for a, b in ((single, direct_s), (double, direct_d))
    ]
    assert max(errors) < 1e-5
    return dict(
        panels=len(h),
        original_direct_residual=float(residual),
        max_boundary_head_difference=float(max(abs(h - dense.head[0]))),
        max_boundary_flux_difference=float(max(abs(j - dense.flux[0]))),
        relative_single_double=errors,
    )


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(
        json.dumps(check(int(sys.argv[2]) if len(sys.argv) > 2 else 8), indent=2) + "\n"
    )
