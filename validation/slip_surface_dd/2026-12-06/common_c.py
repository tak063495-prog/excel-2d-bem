"""Shared helpers for the 2026-12-06 whole-surface path-following evidence."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
B = HERE.parent / "2026-12-05b"
PRIOR = HERE.parent / "2026-12-05"
sys.path.insert(0, str(PRIOR))
sys.path.insert(0, str(B))

from elasticbem.slip_surface_dd.srm import force_balance  # noqa: E402


def json_safe(v):
    if isinstance(v, dict):
        return {str(k): json_safe(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [json_safe(x) for x in v]
    if isinstance(v, np.ndarray):
        return json_safe(v.tolist())
    if isinstance(v, (np.floating,)):
        return float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


def write_json(name, value):
    (HERE / name).write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")


def step_record(problem, rec):
    """Per-step summary with the region / whole-model force residuals (gate 1e-7, unchanged)."""
    res = rec["result"]
    force = force_balance(problem, res)
    mx = max(f["relative_error"] for f in force)
    return dict(F=rec["F"], mean_slip_m=rec["mean_slip_m"], max_slip_m=rec["max_slip_m"],
                sliding_nodes=rec["sliding_nodes"], nodes=rec["nodes"], newton_iterations=rec["newton_iterations"],
                step_control=rec["step_control"], contact=res.report, max_force_rel=mx,
                force_by_region={f["region"]: f["relative_error"] for f in force},
                accepted_force_1e_7=bool(res.report["converged"] and mx <= 1e-7),
                min_compression_kPa=float(np.min(res.compression)))


def summarize(steps, status):
    if not steps:
        return dict(status=status, F_limit=None)
    Fs = [s["F"] for s in steps]
    k = int(np.argmax(Fs))
    last = steps[-1]
    return dict(status=status, F_limit=Fs[k] if status in ("PEAK",) else last["F"], F_max=Fs[k],
                F_last=last["F"], steps=len(steps), sliding_at_limit=last["sliding_nodes"], nodes=last["nodes"],
                all_sliding=last["sliding_nodes"] == last["nodes"], mean_slip_at_end_m=last["mean_slip_m"],
                max_force_rel_at_end=last["max_force_rel"], accepted_steps=sum(s["accepted_force_1e_7"] for s in steps),
                min_compression_at_end_kPa=last["min_compression_kPa"])
