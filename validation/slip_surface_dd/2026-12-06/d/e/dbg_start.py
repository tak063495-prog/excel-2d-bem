"""Debug the arc-length start failure on fine end panels (Case4 chord 0.25, end spacing 0.015625; reproduces the
1-node crawl seen in dense Case1 chord 0.03125). Caches the ClosedInterface in dbg-cache-*.pkl."""
import json, math, os, pickle, sys, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import numpy as np
from threadpoolctl import threadpool_limits
import common_d
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
cid = os.environ.get("CASE", "Case4"); src = os.environ.get("SRC", "b1-refined")
CH = float(os.environ.get("CHORD", ".25")); ESP = float(os.environ.get("END_SPACING", ".015625"))
cache = f"dbg-cache-{cid}-ch{CH:g}-e{ESP:g}.pkl"
d1 = json.load(open(os.path.join(HERE, "d1-fit-lines.json")))
row = next(r for r in d1["rows"] if r["case"] == cid and r["source"] == src)
geo = row["fits"]["circle"]; line = np.asarray(geo["line_m"], float)
if CH != .25:
    common_d.CHORD = CH
    line = common_d.curve(line[0], line[-1], math.radians(geo["dtheta_deg"]), geo["spiral_tan_phi"])[0]
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
with threadpool_limits(1):
    if os.path.exists(cache):
        closed = pickle.load(open(cache, "rb"))
    else:
        closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .25, end_spacing=ESP))
        pickle.dump(closed, open(cache, "wb"))
    kw = eval("dict(" + os.environ.get("KW", "") + ")")
    op = OpeningInterface(closed)
    t = time.time()
    base = dict(control="arclength", tension="mc_cap", first_load=True, branch_guard=True, ds_max=.002, crack_on_cycle=True,
                restart_after_crack=True, pivot_fallback=True, mech_switch=True, plateau_tol=1e-9, max_steps=int(os.environ.get("MAX_STEPS", "8")))
    base.update(kw)
    steps, status = op.follow2(law, **base)
    print("status", status, "t", round(time.time() - t, 1))
    for k, s in enumerate(steps):
        print(k, round(s["F"], 6), s["sliding_nodes"], s["open_nodes"], "%.2e" % s["mean_slip_m"], s["newton_iterations"], "%.2e" % s["step_control"])
    for f in op.failures[:12]:
        print("FAIL", f)
    for e in op.events[:6]:
        print("EV", e)
mk = next((k for k, s in enumerate(steps) if s["sliding_nodes"] + s["open_nodes"] == s["nodes"]), None)
print("MECH", mk, None if mk is None else steps[mk]["F"], "nodes", steps[0]["nodes"], "last F", steps[-1]["F"])
