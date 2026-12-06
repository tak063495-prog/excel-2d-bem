"""arcstart diag 4: Case1 chord 0.03125 arc-length (follow2 options as run_d2_dd) on the cached ClosedInterface of diag 3,
printing every accepted step (callback) and every failure as it happens, so the start and the contact-report failures
can be followed live. Env KW adds follow2 options (e.g. sec_cap_neg_only=True)."""
import json, math, os, pickle, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.path.dirname(HERE), "d")
sys.path[:0] = [D, os.path.dirname(HERE)]
import numpy as np
from threadpoolctl import threadpool_limits
import common_c  # noqa
from elasticbem.slip_surface_dd.contact import Coulomb
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_v1 import MANIFEST
cid = os.environ.get("CASE", "Case1"); CH = float(os.environ.get("CHORD", "0.03125"))
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
closed = pickle.load(open(os.path.join(HERE, f"dbg-cache-{cid}-ch{CH:g}-e0.0625.pkl"), "rb"))
op = OpeningInterface(closed)
class FL(list):
    def append(self, f):
        super().append(f); print("FAIL", f, flush=True)
orig_finish = OpeningInterface.finish
def finish(self, *a, **k):
    res, gap = orig_finish(self, *a, **k)
    if not res.report["converged"]:
        bad = {kk: v for kk, v in res.report.items() if isinstance(v, float) and kk.endswith("relative") and v > 1e-8}
        print("REPORT_FAIL", json.dumps(bad), "open", res.report["open_nodes"], "its", a[5] if len(a) > 5 else k.get("iterations"), flush=True)
    return res, gap
OpeningInterface.finish = finish
t0 = time.time()
def cb(r):
    print("STEP", len(op._steps_seen) if hasattr(op, "_steps_seen") else "", f"F={r['F']:.9f} slide={r['sliding_nodes']} open={r['open_nodes']} "
          f"m={r['mean_slip_m']:.3e} its={r['newton_iterations']} ds={r['step_control']:.3e} caps={len(op.ds_caps)} t={time.time() - t0:.0f}", flush=True)
kw = eval("dict(" + os.environ.get("KW", "") + ")")
base = dict(control="arclength", tension="mc_cap", first_load=True, branch_guard=True, ds_max=.002, crack_on_cycle=True,
            restart_after_crack=True, pivot_fallback=True, mech_switch=True, plateau_tol=1e-9, max_steps=int(os.environ.get("MAX_STEPS", "1000")), callback=cb)
base.update(kw)
_f = op.follow2
with threadpool_limits(int(os.environ.get("THREADS", "2"))):
    # make op.failures print on append: follow2 resets it, so patch after reset via a property-like hook
    orig_init_fail = None
    steps, status = None, None
    import types
    real = OpeningInterface.follow2
    def follow2(self, *a, **k):
        return real(self, *a, **k)
    # hook: wrap step() to swap failures list into FL on first call
    orig_step = OpeningInterface.step
    def step(self, *a, **k):
        if not isinstance(self.failures, FL):
            self.failures = FL(self.failures)
        return orig_step(self, *a, **k)
    OpeningInterface.step = step
    steps, status = op.follow2(law, **base)
kmech = next((k for k, s in enumerate(steps) if s["sliding_nodes"] + s["open_nodes"] == s["nodes"]), None)
print("status", status, "steps", len(steps), "mech", kmech, None if kmech is None else steps[kmech]["F"], "Fmax", max(s["F"] for s in steps),
      "caps", op.ds_caps[:5], "t", round(time.time() - t0))
