"""P17 finite-domain first-step pressure with P19 boundary reconstruction."""

import json, sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "P10_P18"))
from drainage import drainage_step
from fem_consolidation import first_step
import numpy as np

if __name__ == "__main__":
    reference = json.loads((root / "P10_P18/report.json").read_text())
    report = {}
    for plate, case in ((False, "terzaghi"), (True, "mandel")):
        actual, pressure, settlement = drainage_step(
            plate, panels=4, backend="fmm", fields=True
        )
        fem_p, fem_u = first_step(plate, 128)
        coarse_p, coarse_u = first_step(plate, 64)
        diff_p = float(np.linalg.norm(pressure - fem_p) / np.linalg.norm(fem_p))
        diff_u = float(abs(settlement / fem_u - 1))
        refinement = max(
            np.linalg.norm(coarse_p - fem_p) / np.linalg.norm(fem_p),
            abs(coarse_u / fem_u - 1),
        )
        assert max(diff_p, diff_u, refinement) < 1e-3, (
            case,
            diff_p,
            diff_u,
            refinement,
        )
        actual["fem"] = dict(
            nodes=129,
            pressure_relative=diff_p,
            settlement_relative=diff_u,
            refinement_relative=refinement,
        )
        expected = reference[case]["refined"]
        assert abs(actual["relative_pressure"] - expected["relative_pressure"]) < 1e-5
        report[case] = actual
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + "\n")
