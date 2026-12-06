"""arcstart diag 3: mean-slip displacement control start on Case1 chord 0.03125 (dense geometry as dense_reference,
mc_cap). Builds (or loads) the ClosedInterface (pickle dbg-cache-Case1-ch0.03125-e0.0625.pkl, git-ignored), then runs
follow2(control="mean") for a few steps with step() and the branch guard instrumented: for every rejected root logs the
mean slip, the sliding / open node sets, lambda change and the compression at the open nodes."""
import json, math, os, pickle, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.path.dirname(HERE), "d")
sys.path[:0] = [D, os.path.dirname(HERE)]
import numpy as np
from threadpoolctl import threadpool_limits
import common_d
import common_c  # noqa
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
cid = os.environ.get("CASE", "Case1"); CH = float(os.environ.get("CHORD", "0.03125"))
d1 = json.load(open(os.path.join(D, "d1-fit-lines.json")))
row = next(r for r in d1["rows"] if r["case"] == cid and r["source"] == "b1-refined")
geo = row["fits"]["circle"]; line = np.asarray(geo["line_m"], float)
if CH != .25:
    common_d.CHORD = CH
    line = common_d.curve(line[0], line[-1], math.radians(geo["dtheta_deg"]), geo["spiral_tan_phi"])[0]
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
cache = os.path.join(HERE, f"dbg-cache-{cid}-ch{CH:g}-e0.0625.pkl")
LOG = []
orig = OpeningInterface.step
def step(self, law_, pt, pg, lam_prev, ctl, guess=None, *a, **k):
    try:
        x, ln, its, sl, op_ = orig(self, law_, pt, pg, lam_prev, ctl, guess, *a, **k)
    except Exception as e:
        LOG.append(dict(ok=False, err=str(e)[:70], rhs=float(ctl[3]), cl=float(ctl[2]))); raise
    n = self.n
    _, _, s, p = self._state(pt, pg, x[:n], x[n:])
    LOG.append(dict(ok=True, its=its, rhs=float(ctl[3]), cl=float(ctl[2]), dlam=float(ln - lam_prev), F=1 / ln,
                    mean_x=float(np.mean(x[:n])), sliding=np.flatnonzero(sl & ~op_).tolist()[:8], n_sliding=int((sl & ~op_).sum()),
                    opened=np.flatnonzero(op_).tolist()[:8], n_open=int(op_.sum()),
                    p_open_kPa=[round(float(p[i]), 3) for i in np.flatnonzero(op_)[:8]],
                    gap_max_m=float(np.max(pg + self.c.length_scale * x[n:]))))
    return x, ln, its, sl, op_
OpeningInterface.step = step
with threadpool_limits(int(os.environ.get("THREADS", "2"))):
    if os.path.exists(cache):
        closed = pickle.load(open(cache, "rb"))
    else:
        t = time.time()
        closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .25, end_spacing=.0625, grading=.5))
        print("build", round(time.time() - t), "s", flush=True)
        pickle.dump(closed, open(cache, "wb"))
    op = OpeningInterface(closed)
    kw = eval("dict(" + os.environ.get("KW", "") + ")")
    base = dict(control="mean", tension="mc_cap", first_load=True, branch_guard=True, ds_max=.002, crack_on_cycle=True,
                restart_after_crack=True, pivot_fallback=True, mech_switch=True, plateau_tol=1e-9, max_steps=int(os.environ.get("MAX_STEPS", "4")))
    base.update(kw)
    steps, status = op.follow2(law, **base)
print("status", status, "n", op.n, "p0 min/max", float(op.p0.min()), float(op.p0.max()), "apex", case["c"] / math.tan(math.radians(case["phi_deg"])))
for r in LOG:
    print(json.dumps(r))
for k, s in enumerate(steps):
    print("STEP", k, s["F"], s["sliding_nodes"], s["open_nodes"], "%.3e" % s["mean_slip_m"])
for f in op.failures:
    print("FAIL", f)
