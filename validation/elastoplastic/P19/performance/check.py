"""Compare the homogeneous 3D undrained cube against its analytic and Dense solutions."""

from pathlib import Path
import sys
import json

import numpy as np

root = Path(__file__).resolve().parents[4]
sys.path[:0] = [
    str(root / "source/elastic_bem_unified"),
    str(root / "validation/elastoplastic/P10_P18"),
]
from cube import run

if __name__ == "__main__":
    results = {}
    for n, order, panel_order, utol, ptol in [
        (1, 10, 2, 1e-6, 3e-4),
        (3, 8, 0, 4e-5, 0.05),
    ]:
        dense, fmm = (
            run(backend, order, n, panel_order) for backend in ("dense", "fmm")
        )
        for r in (dense, fmm):
            assert r["boundary_residual"] <= 1e-8
            assert r["displacement_error_m"] < utol and r["pressure_error_kPa"] < ptol
        assert n == 1 or fmm["far_pairs"] > 0
        np.testing.assert_allclose(fmm["values"], dense["values"], rtol=1e-6, atol=1e-8)
        results[n] = [dense, fmm]
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(results, indent=2) + "\n")
