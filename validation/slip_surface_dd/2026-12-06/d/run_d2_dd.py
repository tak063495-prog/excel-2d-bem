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
SP, ESP = float(os.environ.get("SPACING", ".5")), float(os.environ.get("END_SPACING", ".0625"))
TAG = "" if (SP, ESP) == (.5, .0625) else f"-h{SP:g}-e{ESP:g}"
ISP = float(os.environ["INTERFACE_SPACING"]) if os.environ.get("INTERFACE_SPACING") else None  # extra panels along the cut
GR = float(os.environ.get("GRADING", ".5"))
TAG += ("" if ISP is None else f"-i{ISP:g}") + ("" if GR == .5 else f"-g{GR:g}")
CH = float(os.environ.get("CHORD", "0.25"))  # chord of the circle/spiral polyline (fit JSON uses 0.25)
TAG += ("" if CH == .25 else f"-ch{CH:g}") + ("" if os.environ.get("PLATEAU_TOL", "1e-5") == "1e-5" else "-pt" + os.environ["PLATEAU_TOL"])
OUT = sys.argv[5] if len(sys.argv) > 5 else f"d2-{cid}-{source}-{shape}-{mode}{'-pm' if PM else ''}{TAG}.json"
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists")
d1 = json.load(open(os.path.join(HERE, os.environ.get("D1", "d1-fit-lines.json"))))
row = next(r for r in d1["rows"] if r["case"] == cid and r["source"] == source)
geo = row["original"] if shape == "original" else row["fits"][shape]
line = np.asarray(geo["line_m"], float)
if shape != "original" and CH != .25:
    import common_d
    common_d.CHORD = CH
    line = common_d.curve(line[0], line[-1], math.radians(geo["dtheta_deg"]), geo["spiral_tan_phi"])[0]
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
tp = math.tan(math.radians(case["phi_deg"]))
law = Coulomb(case["c"], tp)
with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
    t0 = time.time()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, SP, end_spacing=ESP, grading=GR, interface_spacing=ISP))
    build = time.time() - t0
    op = OpeningInterface(closed)
    t1 = time.time()
    steps, status = op.follow2(law, control="arclength", tension=mode, first_load=True, branch_guard=True, ds_max=.002,
                               crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True, pivot_march=PM,
                               mech_switch=os.environ.get("MECH", "1") == "1",
                               plateau_tol=float(os.environ.get("PLATEAU_TOL", "1e-5")),
                               max_steps=int(os.environ.get("MAX_STEPS", "600")))
    path_s = time.time() - t1
recs = [record(closed, s) for s in steps]
from elasticbem.slip_surface_dd.srm import force_balance  # noqa: E402
for r, s_ in zip(recs, steps):
    r["max_tension_kPa"] = s_["result"].report.get("max_tension_kPa")
    r["force_rel_regions"] = {f["region"]: f["relative_error"] for f in force_balance(closed, s_["result"])}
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
mech = [i for i, r in enumerate(recs) if r["sliding_nodes"] + r["open_nodes"] == r["nodes"]]
if mech:
    k0_ = mech[0]
    post = [r for r in recs[k0_:] if r["sliding_nodes"] + r["open_nodes"] == r["nodes"]]
    mm = np.array([r["mean_slip_m"] for r in post]); ff = np.array([r["F"] for r in post])
    slope = float(np.polyfit(mm, ff, 1)[0]) if len(post) >= 3 and np.ptp(mm) > 0 else None
    s["post_mechanism"] = dict(first_step=k0_, F_first=recs[k0_]["F"], m_first_m=recs[k0_]["mean_slip_m"],
                               F_end=recs[-1]["F"], m_end_m=recs[-1]["mean_slip_m"], dF_dm_per_m=slope,
                               rel_rise_per_10mm=None if slope is None else slope * .01 / recs[k0_]["F"])
s["limit_reached"] = bool((s["status"] in ("PLATEAU", "PEAK") or s["status"].startswith("PIVOT_LIMIT")) and s.get("mechanism"))
s["F_kind"] = "whole-surface limit" if s["limit_reached"] else "DIAGNOSTIC (no plateau/peak with mechanism)"
s["rel"] = {k: (None if s.get("F_max") is None else s["F_max"] / case[k] - 1) for k in ("espfem", "fem")}
fails = {}
for f in op.failures:
    fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
write_json(OUT, dict(case=cid, source=source, shape=shape, tension=mode, pivot_march=PM, spacing_m=SP, end_spacing_m=ESP, interface_spacing_m=ISP, grading=GR, chord_m=CH, c=case["c"], phi_deg=case["phi_deg"],
                     line_m=line, nodes=closed.n if hasattr(closed, "n") else None, summary=s, events=op.events,
                     failure_counts=fails, timing=dict(contact_build_s=build, path_s=path_s), steps=recs))
print(f"{cid} {source} {shape} {mode}: {status} Fmax={s.get('F_max')} limit={s['limit_reached']} rel={s['rel']} "
      f"at_peak={s.get('at_peak')} end slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} "
      f"slip_cv={s.get('last_slip_cv')} gap={s.get('last_max_gap_m')} t_build={build:.0f}s t_path={path_s:.0f}s fails={fails}", flush=True)
