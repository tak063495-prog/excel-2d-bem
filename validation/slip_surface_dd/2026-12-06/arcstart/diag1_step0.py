"""arcstart diag 1 (2026-12-06): instrument OpeningInterface.step on the dbg_start reproduction (Case4 chord 0.25,
end spacing 0.015625, mc_cap, arc-length) and log, for every step call, the control, the guess, and the first
Newton iteration (residual norms, Newton direction in lambda, full-step lambda, condition estimate)."""
import json, math, os, pickle, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.path.dirname(HERE), "d")
sys.path[:0] = [D, os.path.dirname(HERE)]
import numpy as np
from threadpoolctl import threadpool_limits
import common_d
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd import opening as OPM
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST

cid = os.environ.get("CASE", "Case4"); src = os.environ.get("SRC", "b1-refined")
CH = float(os.environ.get("CHORD", ".25")); ESP = float(os.environ.get("END_SPACING", ".015625"))
cache = os.path.join(D, "e", f"dbg-cache-{cid}-ch{CH:g}-e{ESP:g}.pkl")
d1 = json.load(open(os.path.join(D, "d1-fit-lines.json")))
row = next(r for r in d1["rows"] if r["case"] == cid and r["source"] == src)
geo = row["fits"]["circle"]; line = np.asarray(geo["line_m"], float)
if CH != .25:
    common_d.CHORD = CH
    line = common_d.curve(line[0], line[-1], math.radians(geo["dtheta_deg"]), geo["spiral_tan_phi"])[0]
case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
LOG = []
orig_step = OpeningInterface.step

def step(self, law, prev_t, prev_g, lam_prev, control, guess=None, tol=1e-9, max_iter=100, pressure=0., floor=None):
    n, L = self.n, self.c.length_scale
    x = np.zeros(2 * n) if guess is None else np.array(guess[0], float)
    lam = lam_prev if guess is None else float(guess[1])
    R, J, dl, slide, opened = self.residual(law, prev_t, prev_g, x[:n], x[n:], lam, True, pressure)
    rec = dict(call=len(LOG), lam_prev=lam_prev, F_prev=1 / lam_prev, guess=guess is not None, lam_guess=lam,
               ctl=control[0], cl=float(control[2]) if control[0] == "linear" else None,
               rhs=float(control[3]) if control[0] == "linear" else None,
               cx_nnz=int(np.count_nonzero(control[1])) if control[0] == "linear" else None,
               guess_x_absmax=float(np.max(abs(x))), sliding_at_guess=np.flatnonzero(slide).tolist()[:10],
               n_sliding_at_guess=int(slide.sum()), Rmax=float(np.max(abs(R))))
    prev_slide = np.abs(self.s0 + self.c.shear_response @ prev_t + self.Sg @ prev_g)
    if control[0] == "linear":
        _, cx, cl, rhs = control
        gval = float(cx @ x + cl * (lam - lam_prev) - rhs)
        Jf = np.zeros((2 * n + 1, 2 * n + 1)); Jf[:2 * n, :2 * n] = J; Jf[:2 * n, -1] = dl; Jf[-1, :2 * n] = cx; Jf[-1, -1] = cl
        Fv = np.r_[R, gval]
        d = np.linalg.solve(Jf, -Fv)
        rec.update(gval=gval, dlam_newton=float(d[-1]), lam_fullstep=float(lam + d[-1]), dx_absmax=float(np.max(abs(d[:-1]))),
                   cond_Jf=float(np.linalg.cond(Jf)), row_last_norm=float(np.linalg.norm(Jf[-1])), col_last_norm=float(np.linalg.norm(Jf[:, -1])),
                   dl_nnz=int(np.count_nonzero(dl)))
    try:
        out = orig_step(self, law, prev_t, prev_g, lam_prev, control, guess, tol, max_iter, pressure, floor)
        rec.update(ok=True, its=out[2], lam_out=out[1], dlam=out[1] - lam_prev, x_absmax=float(np.max(abs(out[0]))),
                   n_slide_out=int(np.count_nonzero(out[3])))
        return out
    except Exception as e:
        rec.update(ok=False, err=str(e)[:80])
        raise
    finally:
        LOG.append(rec)

OpeningInterface.step = step
with threadpool_limits(int(os.environ.get("THREADS", "1"))):
    closed = pickle.load(open(cache, "rb")) if os.path.exists(cache) else ClosedInterface(
        cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .25, end_spacing=ESP))
    kw = eval("dict(" + os.environ.get("KW", "") + ")")
    op = OpeningInterface(closed)
    base = dict(control="arclength", tension="mc_cap", first_load=True, branch_guard=True, ds_max=.002, crack_on_cycle=True,
                restart_after_crack=True, pivot_fallback=True, mech_switch=True, plateau_tol=1e-9, max_steps=int(os.environ.get("MAX_STEPS", "6")))
    base.update(kw)
    t = time.time()
    steps, status = op.follow2(law, **base)
    print("status", status, "t", round(time.time() - t, 1), "n", op.n, "L", closed.length_scale, "E", closed.stress_scale)
for r in LOG:
    print(json.dumps({k: (round(v, 10) if isinstance(v, float) else v) for k, v in r.items()}))
for k, s in enumerate(steps):
    print("STEP", k, s["F"], s["sliding_nodes"], "%.3e" % s["mean_slip_m"], s["newton_iterations"], "%.3e" % s["step_control"])
for f in op.failures[:10]:
    print("FAIL", f)
