"""Reuse the steady P10 analytical cases on the P19 collocation solver."""

import json, sys
from pathlib import Path
from verify_hydro import steady

if __name__ == "__main__":
    results = {}
    for d in (2, 3):
        for case in ("layered", "neumann", "zero", "gradient"):
            row = steady(d, 2 if d == 2 else 1, case, backend="fmm")
            assert row["boundary_residual"] < 1e-8 and max(row.values()) < 1e-6, (
                case,
                row,
            )
            results[f"{d}D-{case}"] = row
    Path(sys.argv[1]).write_text(json.dumps(results, indent=2) + "\n")
