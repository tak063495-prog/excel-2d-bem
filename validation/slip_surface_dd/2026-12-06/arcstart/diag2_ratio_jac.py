"""arcstart diag 2: (i) predictor overshoot after the first load step for coarse vs fine end panels (Case4 chord 0.25,
end spacing 0.0625 / 0.015625; fix OFF): secant W-length, ds, ratio, predicted lambda, sliding node, its slip and panel
length; (ii) Jacobian check: analytic generalized Jacobian of OpeningInterface.residual (+ dl column) vs central
finite differences at the converged first-load state and at the uncapped predictor (non-smooth points avoided by
checking that the active sets of the +-h evaluations agree)."""
import math, os, pickle, sys
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.path.dirname(HERE), "d")
sys.path[:0] = [D, os.path.dirname(HERE)]
import numpy as np
import common_d  # noqa
import common_c  # noqa (adds 2026-12-05 and 2026-12-05b to sys.path)
from elasticbem.slip_surface_dd.contact import Coulomb
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_v1 import MANIFEST
case = next(c for c in MANIFEST["cases"] if c["id"] == "Case4")
law0 = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
for esp in ("0.0625", "0.015625"):
    closed = pickle.load(open(os.path.join(D, "e", f"dbg-cache-Case4-ch0.25-e{esp}.pkl"), "rb"))
    op = OpeningInterface(closed)
    n, L = op.n, closed.length_scale
    rec = {}
    orig = OpeningInterface.step
    calls = []
    def step(self, law, prev_t, prev_g, lam_prev, control, guess=None, *a, **k):
        calls.append((law, prev_t.copy(), prev_g.copy(), lam_prev, control, guess, k.get("pressure", 0.)))
        return orig(self, law, prev_t, prev_g, lam_prev, control, guess, *a, **k)
    OpeningInterface.step = step
    steps, status = op.follow2(law0, control="arclength", tension="mc_cap", first_load=True, branch_guard=True, ds_max=.002,
                               crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True, mech_switch=True,
                               plateau_tol=1e-9, max_steps=2, sec_ratio_max=0)
    OpeningInterface.step = orig
    s0 = steps[0]
    k = int(np.argmax(abs(s0["result"].jump)))
    print(f"e{esp}: n={n} first-load F={s0['F']:.6f} sliding={s0['sliding_nodes']} node={k} slip={s0['result'].jump[k]:.3e} m "
          f"mean_slip={s0['mean_slip_m']:.3e} m arc ratio(ds/|sec|_W)={op.arc_ratios[:2]} failures={[f['reason'][:40] for f in op.failures[:2]]}")
    # predictor of the 2nd step
    law, pt, pg, lam_prev, ctl, guess, pr = calls[1]
    print(f"   step2: lam_prev={lam_prev:.6f} lam_guess={guess[1]:.6f} (F_guess={1/guess[1] if guess[1] else float('inf'):.4f}) "
          f"cx_nnz={np.count_nonzero(ctl[1])} ds={ctl[3]:.3e}")
    # Jacobian check at the converged state of step 1 (x = 0 increment from it) and at the predictor
    for label, x0, lam in (("converged state", np.zeros(2 * n), lam_prev), ("uncapped predictor", np.asarray(guess[0], float), guess[1]),
                           ("converged state + fixed perturbation 1e-9 (seed 0)", 1e-9 * np.random.default_rng(0).standard_normal(2 * n), lam_prev * (1 - 1e-4))):
        R, J, dl, sl, opn = op.residual(law, pt, pg, x0[:n], x0[n:], lam, True, pr)
        # evaluate the analytic Jacobian with the active set of the +-h evaluations (same branch)
        Jfull = np.c_[J, dl]
        h = 1e-7 * max(1., np.max(abs(x0)))
        cols = list(range(0, 2 * n, max(1, (2 * n) // 40))) + [k, n + k, 2 * n]
        errs, skipped = [], 0
        for c in cols:
            e = np.zeros(2 * n + 1); e[c] = h if c < 2 * n else 1e-7 * lam
            hp = e[c]
            xp, xm = x0 + e[:-1], x0 - e[:-1]
            Rp, _, _, slp, opp = op.residual(law, pt, pg, xp[:n], xp[n:], lam + e[-1], True, pr)
            Rm, _, _, slm, opm = op.residual(law, pt, pg, xm[:n], xm[n:], lam - e[-1], True, pr)
            if (slp != slm).any() or (opp != opm).any():
                skipped += 1
                continue
            fd = (Rp - Rm) / (2 * hp)
            _, Jp, dlp, _, _ = op.residual(law, pt, pg, xp[:n], xp[n:], lam + e[-1], True, pr)
            Jc = np.c_[Jp, dlp][:, c]
            errs.append(np.max(abs(fd - Jc)) / max(np.max(abs(Jc)), 1e-300))
        print(f"   Jacobian [{label}] lam={lam:.4f} sliding={int(sl.sum())} columns checked={len(errs)} skipped(non-smooth)={skipped} "
              f"max rel err={(max(errs) if errs else float('nan')):.2e}")
