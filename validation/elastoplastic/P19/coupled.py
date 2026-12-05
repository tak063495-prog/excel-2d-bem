"""Compare a coupled MC loading/unloading sequence against the PR14 Dense capture."""

import json
import sys
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "P10_P18"))
from confined import confined

if __name__ == "__main__":
    history = []
    refs = confined(history, hydraulic_backend="fmm")
    dense = json.loads((root / "P10_P18/pr14_dense/history.json").read_text())
    errors = {}
    for before, after in zip(dense["history"], history, strict=True):
        for key in ("pressure_kPa", "settlement_m", *before["plastic_history"]):
            a, b = (
                r[key] if key in r else r["plastic_history"][key]
                for r in (before, after)
            )
            difference = float(np.max(abs(np.subtract(a, b))))
            errors[key] = max(errors.get(key, 0.0), difference)
    assert all(v < 1e-6 for v in errors.values()), errors
    Path(sys.argv[1]).write_text(
        json.dumps(
            dict(history=history, reference_errors=refs, dense_max_absolute=errors),
            indent=2,
        )
        + "\n"
    )
