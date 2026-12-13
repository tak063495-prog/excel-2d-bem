"""Replay two independently fitted nested corner meshes at the same fixed points."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from run_quadratic import run


def _difference(a, b):
    # Plane strain includes zz and both symmetric shear entries.
    d = a-b
    return np.sqrt(np.sum(d*d, axis=1)+d[:, 3]**2)


def _check_pair(a, b):
    method = "SAMPLED_INTEGRAL_FLOW_PASSED"
    for r in (a, b):
        if (r.get("status") != method or r.get("sampled_integral_flow_passed") is not True
                or r.get("sampled_yield_passed") is not True or not r.get("corner_refinement")
                or len(r["stages"]) != len(r["strength_factors"]) or not r["stages"]):
            raise ValueError("Require two complete passing corner analyses")
    left, right = a["corner_refinement"], b["corner_refinement"]
    if (a["input_hashes"] != b["input_hashes"] or a["strength_factors"] != b["strength_factors"]
            or dict(left, levels=left["levels"]+1) != right
            or a["cells"] >= b["cells"] or a["boundary_dof"] >= b["boundary_dof"]):
        raise ValueError("Require consecutive levels of the same model, path and refinement method")


def _fixed_table(folder, index, points):
    # Read only the freshly replayed CSV. User groups follow all automatic
    # monitors in the exact order of the probe file.
    table = np.loadtxt(folder/f"probes_{index:02}.csv", delimiter=",", skiprows=1, ndmin=2)
    rows = table[-len(points):]
    if (rows.shape != (len(points), 18) or not np.isfinite(rows).all()
            or not np.array_equal(rows[:, 1:3], points)):
        raise ValueError("Fixed comparison coordinates do not match the replay")
    return rows


def compare(trial, coarse, fine, probes, out, *, stress_limit_kpa=None):
    """Rebuild both fields from their coefficients before measuring sensitivity."""
    if stress_limit_kpa is not None and (not math.isfinite(stress_limit_kpa) or stress_limit_kpa < 0):
        raise ValueError("A finite nonnegative stress tolerance is required")
    saved = [json.loads(f.read_bytes()) for f in (coarse, fine)]
    _check_pair(*saved)
    fixed = json.loads(probes.read_bytes())
    if not isinstance(fixed, dict) or not fixed:
        raise ValueError("Named fixed probes are required")
    groups = [name for name, rows in fixed.items() for _ in rows]
    points = np.asarray([point for rows in fixed.values() for point in rows], float)
    if (points.shape != (len(groups), 2) or not len(points) or not np.isfinite(points).all()
            or len(np.unique(points, axis=0)) != len(points)):
        raise ValueError("Require distinct finite 2D comparison points")
    out.mkdir(parents=True, exist_ok=False)
    fields = []
    for path, name, original in zip((coarse, fine), ("coarse", "fine"), saved, strict=True):
        settings = dict(original["corner_refinement"])
        corner = settings.pop("point")
        settings.pop("original_cells")
        fields.append(run(trial, out/name, path, corner=corner, probes=probes, **settings))
    a, b = fields
    _check_pair(a, b)
    rows, stages = [], []
    for i, fs in enumerate(a["strength_factors"], 1):
        x, y = [_fixed_table(out/name, i, points) for name in ("coarse", "fine")]
        raw = _difference(x[:, 3:7], y[:, 3:7])
        local = _difference(x[:, 9:13], y[:, 9:13])
        if not np.isfinite(raw).all() or not np.isfinite(local).all():
            raise ValueError("Nonfinite stress difference")
        j = int(local.argmax())
        stages.append(dict(fs=fs, maximum_p2_kPa=float(raw.max()),
                           maximum_local_kPa=float(local[j]), rms_local_kPa=float(np.linalg.norm(local)/math.sqrt(len(points))),
                           worst_group=groups[j], worst_point=points[j].tolist()))
        rows.extend([fs, group, *xy, u, v] for group, xy, u, v in zip(groups, points, raw, local, strict=True))
    peak = max(s["maximum_local_kPa"] for s in stages)
    passed = None if stress_limit_kpa is None else peak <= stress_limit_kpa
    result = dict(status="MEASURED_ONLY" if passed is None else
                  "SAMPLED_STRESS_DIFFERENCE_PASSED" if passed else "UNRESOLVED_STRESS_DIFFERENCE",
                  input_hashes=a["input_hashes"], cells=[a["cells"], b["cells"]],
                  boundary_dof=[a["boundary_dof"], b["boundary_dof"]], samples_per_stage=len(points),
                  stages=stages, maximum_local_kPa=peak, stress_limit_kPa=stress_limit_kpa,
                  sampled_difference_passed=passed, global_safety_factor=None, safety_factor_estimate=None,
                  interpretation="Fixed-point local stress differences only. No continuum or safety-factor certification.")
    with (out/"differences.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["fs", "group", "x_m", "y_m", "p2_difference_kPa", "local_difference_kPa"])
        writer.writerows(rows)
    (out/"comparison.json").write_text(json.dumps(result, allow_nan=False, indent=2), encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("coarse", type=Path, help="Saved quadratic.json of the coarser mesh")
    parser.add_argument("fine", type=Path, help="Saved quadratic.json of the next finer mesh")
    parser.add_argument("--probes", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--stress-limit-kpa", type=float, help="Optional maximum local stress difference at any stage")
    print(compare(**vars(parser.parse_args()))["status"])
