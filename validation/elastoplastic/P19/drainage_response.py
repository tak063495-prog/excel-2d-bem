"""P17 finite-domain first-step pressure with P19 boundary reconstruction."""

import json, sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "P10_P18"))
from drainage import drainage_step

if __name__ == "__main__":
    reference = json.loads((root / "P10_P18/report.json").read_text())
    report = {}
    for plate, case in ((False, "terzaghi"), (True, "mandel")):
        actual = drainage_step(plate, panels=4, backend="fmm")
        expected = reference[case]["refined"]
        assert abs(actual["relative_pressure"] - expected["relative_pressure"]) < 1e-5
        report[case] = actual
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + "\n")
