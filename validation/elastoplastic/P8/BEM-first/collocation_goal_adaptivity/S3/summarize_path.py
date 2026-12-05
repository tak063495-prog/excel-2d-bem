"""Pair continuation trials with independent off-node checks by load frame."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def read(path):
    return json.loads(path.read_text())


def summarize(path, audit):
    provenance = read(audit/"provenance.json")
    for name, digest in provenance["input_hashes"].items():
        if hashlib.sha256((path/name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != digest:
            raise ValueError("Audit and solver archives differ")
    report = read(audit/"report.json")
    frozen = read(Path(__file__).resolve().parents[1]/"S1/case3_holdout.json")
    if report["points"] != frozen["points"] or not report["complete_accepted_path_replayed"]:
        raise ValueError("Incomplete or inconsistent holdout")
    rows = []
    for frame in read(audit/"frames.json"):
        errors = np.asarray(frame["relative_errors"])
        rows.append(dict(F=frame["strength_factor"], gravity=frame["gravity_load_factor"],
                         domain_rms=float(np.sqrt(np.mean(errors[23:]**2))),
                         maximum=float(errors.max()), above_one_percent=int(sum(errors[23:]>.01))))
    trials = []
    for event in read(path/"events.json"):
        detail = event["detail"]
        trials.append(dict(code=event["code"], F=detail.get("F", event.get("parent_F")), step=event["step"],
                           last_residual=detail.get("residual_history", [None])[-1],
                           physical=detail.get("physical_checks", detail if "relative_force_imbalance" in detail else None)))
    return dict(Fs=None, checksums=provenance["input_hashes"], samples=len(report["points"]), trials=trials, frames=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("path", "audit", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(summarize(args.path, args.audit), indent=2, allow_nan=False)+"\n")
