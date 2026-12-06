"""C7: no tension cut-off variants (follow2 tension="closed" | "mc_cap"; default "cutoff" for reference) on the
planar cut (Case1 / Case4, rigid-wedge LE upper reference) and the refined slope lines (Case1-4, eSPFEM / FEM).
Path: follow2 pseudo-arc-length, first step load-controlled, branch guard, ds_max 2 mm, crack_on_cycle, pivot fallback.
Usage: run_c7_tension.py planar|slope CASE_INDEX MODE [OUT.json]   (refuses an existing OUT)"""
import math
import os
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS, record, summary
from run_c3_slopes import lines
from run_v1 import MANIFEST

what, k, mode = sys.argv[1], int(sys.argv[2]), sys.argv[3]
# PIVOT_MARCH="h0,hmin,hmax" (env): after the arc-length Newton fails, march F upward by active-set pivoting
PM = tuple(float(v) for v in os.environ["PIVOT_MARCH"].split(",")) if os.environ.get("PIVOT_MARCH") else None
case = MANIFEST["cases"][k]
OUT = sys.argv[4] if len(sys.argv) > 4 else f"c7-tension-{what}-{case['id']}-{mode}{'-pm' if os.environ.get('PIVOT_MARCH') else ''}.json"
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists")
tp = math.tan(math.radians(case["phi_deg"]))
law = Coulomb(case["c"], tp)
if what == "planar":
    line = np.array([[6., 10.], [16., 4.]])
    theta = math.atan2(6., 10.)
    Lc = float(np.linalg.norm(line[1] - line[0]))
    W = MATERIAL["gamma"] * 12.
    refs = dict(LE_rigid_wedge_upper=(case["c"] * Lc + tp * W * math.cos(theta)) / (W * math.sin(theta)))
else:
    line = np.asarray(lines("refined")[case["id"]], float)
    refs = dict(eSPFEM=case["espfem"], FEM=case["fem"])
with threadpool_limits(limits=int(os.environ.get("THREADS", "2"))):
    t0 = time.time()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    build = time.time() - t0
    op = OpeningInterface(closed)
    t1 = time.time()
    steps, status = op.follow2(law, control="arclength", tension=mode, first_load=True, branch_guard=True, ds_max=.002,
                               crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True,
                               pivot_march=PM,
                               max_steps=int(os.environ.get("MAX_STEPS", "800")))
    path_s = time.time() - t1
recs = [record(closed, s) for s in steps]
for r, s_ in zip(recs, steps):
    r["max_tension_kPa"] = s_["result"].report.get("max_tension_kPa")
s = summary(recs, status)
if recs:
    kp = int(np.argmax([r["F"] for r in recs]))
    s["at_peak"] = dict(step=kp, F=recs[kp]["F"], sliding=recs[kp]["sliding_nodes"], open=recs[kp]["open_nodes"],
                        mean_slip_m=recs[kp]["mean_slip_m"], max_force_rel=recs[kp]["max_force_rel"],
                        max_tension_kPa=recs[kp]["max_tension_kPa"])
s["limit_reached"] = bool((s["status"] in ("PLATEAU", "PEAK") or s["status"].startswith("PIVOT_LIMIT"))
                         and s.get("mechanism"))
s["pivot_march"] = PM
s["F_kind"] = "whole-surface limit" if s["limit_reached"] else "DIAGNOSTIC (no plateau/peak with mechanism)"
s["rel"] = {kk: (None if s.get("F_max") is None else s["F_max"] / v - 1) for kk, v in refs.items()}
fails = {}
for f in op.failures:
    fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
out = dict(geometry=what, case=case["id"], tension=mode, c=case["c"], phi_deg=case["phi_deg"],
           apex_c_cot_phi_kPa=case["c"] / tp if tp > 0 else None, references=refs, summary=s, events=op.events,
           failure_counts=fails, timing=dict(contact_build_s=build, path_s=path_s), steps=recs)
write_json(OUT, out)
print(f"{what} {case['id']} {mode}: {status} Fmax={s.get('F_max')} rel={s['rel']} limit={s['limit_reached']} "
      f"at_peak={s.get('at_peak')} end slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} "
      f"force_end={s.get('max_force_rel_end')} t_build={build:.0f}s t_path={path_s:.0f}s fails={fails}", flush=True)
