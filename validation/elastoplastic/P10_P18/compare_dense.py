"""Capture a Dense run, or compare two captures from different solver checkouts."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from confined import confined


def capture(output):
    history = []
    references = confined(history)
    output.write_text(
        json.dumps(dict(history=history, reference_errors=references), indent=2) + "\n"
    )


def compare(before, after, output):
    runs = [json.loads(path.read_text())["history"] for path in (before, after)]
    if any([row["load_kPa"] for row in run] != [-10.0, -25.0, -18.0] for run in runs):
        raise ValueError("Incomplete loading history")
    differences = {}
    for a, b in zip(*runs):
        for key in ("pressure_kPa", "settlement_m", *a["plastic_history"]):
            left, right = (
                r[key] if key in r else r["plastic_history"][key] for r in (a, b)
            )
            if np.shape(left) != np.shape(right):
                raise ValueError(f"Different {key} shape between captures")
            delta = float(np.max(np.abs(np.subtract(left, right))))
            if not np.isfinite(delta):
                raise ValueError(f"Invalid {key} difference")
            differences[key] = max(differences.get(key, 0.0), delta)
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest() for p in (before, after)]
    report = dict(
        max_absolute_differences=differences,
        capture_sha256=hashes,
        captures_identical=hashes[0] == hashes[1],
    )
    output.write_text(json.dumps(report, indent=2) + "\n")
    if not report["captures_identical"]:
        raise SystemExit("Dense captures differ; inspect fields and reference errors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="cmd", required=True)
    commands.add_parser("capture").add_argument("output", type=Path)
    comparison = commands.add_parser("compare")
    for arg in ("before", "after", "output"):
        comparison.add_argument(arg, type=Path)
    args = parser.parse_args()
    if args.cmd == "capture":
        capture(args.output)
    else:
        compare(args.before, args.after, args.output)
