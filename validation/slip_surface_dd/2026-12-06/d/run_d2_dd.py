"""D2: DD path following (follow2 pseudo-arc-length, first load step, branch guard, ds_max 2 mm, crack_on_cycle,
pivot fallback) on a fitted circle / log-spiral (or the original line) from d1-fit-lines.json.
Usage: run_d2_dd.py CASE SOURCE SHAPE TENSION [OUT.json]   SHAPE in circle|logspiral|original,
TENSION in mc_cap (main: FEM has no tension cut-off) | closed | cutoff (reference). Env PIVOT_MARCH="h0,hmin,hmax",
MAX_STEPS, THREADS, D1 (fit JSON). Refuses an existing OUT."""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import numpy as np  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402

from common_d import write_json  # noqa: E402
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb  # noqa: E402
from elasticbem.slip_surface_dd.geometry import cut_model  # noqa: E402
from elasticbem.slip_surface_dd.opening import OpeningInterface  # noqa: E402
from run_c2_verify_opening import MATERIAL, CONDITIONS, record, summary  # noqa: E402
from run_v1 import MANIFEST  # noqa: E402

cid, source, shape, mode = sys.argv[1:5]
PM = tuple(float(v) for v in os.environ["PIVOT_MARCH"].split(",")) if os.environ.get("PIVOT_MARCH") else None
OUT = sys.argv[5] if len(sys.argv) > 5 else f"d2-{cid}-{source}-{shape}-{mode}{'-pm' if PM else ''}.json"
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists")
d1 = json.load(open(os.path.join(HERE, os.environ.get("D1", "d1-fit-lines.json"))))
row = next(r for r in d1["rows"] if r["case"] == cid and r["source"] == source)
geo = row["original"] if shape == "original" else row["fits"][shape]
line = np.asarray(geo["line_m"], float)
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
tp = math.tan(math.radians(case["phi_deg"]))
law = Coulomb(case["c"], tp)
with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
    t0 = time.time()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    build = time.time() - t0
    op = OpeningInterface(closed)
    t1 = time.time()
    steps, status = op.follow2(law, control="arclength", tension=mode, first_load=True, branch_guard=True, ds_max=.002,
                               crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True, pivot_march=PM,
                               mech_switch=os.environ.get("MECH", "1") == "1",
                               max_steps=int(os.environ.get("MAX_STEPS", "600")))
    path_s = time.time() - t1
recs = [record(closed, s) for s in steps]
for r, s_ in zip(recs, steps):
    r["max_tension_kPa"] = s_["result"].report.get("max_tension_kPa")
s = summary(recs, status)
if recs:
    kp = int(np.argmax([r["F"] for r in recs]))
    jt = np.asarray(steps[-1]["result"].jump, float)
    s["at_peak"] = dict(step=kp, F=recs[kp]["F"], sliding=recs[kp]["sliding_nodes"], open=recs[kp]["open_nodes"],
                        mean_slip_m=recs[kp]["mean_slip_m"], max_force_rel=recs[kp]["max_force_rel"],
                        max_tension_kPa=recs[kp]["max_tension_kPa"])
    # rigid-rotation indicator at the last step: slip uniformity (circle rigid rotation -> uniform tangential slip)
    s["last_slip_cv"] = float(np.std(jt) / max(abs(np.mean(jt)), 1e-300))
    s["last_max_gap_m"] = recs[-1]["max_gap_m"]
s["limit_reached"] = bool((s["status"] in ("PLATEAU", "PEAK") or s["status"].startswith("PIVOT_LIMIT")) and s.get("mechanism"))
s["F_kind"] = "whole-surface limit" if s["limit_reached"] else "DIAGNOSTIC (no plateau/peak with mechanism)"
s["rel"] = {k: (None if s.get("F_max") is None else s["F_max"] / case[k] - 1) for k in ("espfem", "fem")}
fails = {}
for f in op.failures:
    fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
write_json(OUT, dict(case=cid, source=source, shape=shape, tension=mode, pivot_march=PM, c=case["c"], phi_deg=case["phi_deg"],
                     line_m=line, nodes=closed.n if hasattr(closed, "n") else None, summary=s, events=op.events,
                     failure_counts=fails, timing=dict(contact_build_s=build, path_s=path_s), steps=recs))
print(f"{cid} {source} {shape} {mode}: {status} Fmax={s.get('F_max')} limit={s['limit_reached']} rel={s['rel']} "
      f"at_peak={s.get('at_peak')} end slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} "
      f"slip_cv={s.get('last_slip_cv')} gap={s.get('last_max_gap_m')} t_build={build:.0f}s t_path={path_s:.0f}s fails={fails}", flush=True)
