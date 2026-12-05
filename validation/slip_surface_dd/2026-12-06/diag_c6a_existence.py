"""Diagnostic (small): existence of an admissible contact state near the cracked node of a slope case.
Runs follow2 (first_load, crack_on_cycle, release, restart, open_mouth OFF) to its stop, takes the last converged
state (lambda fixed), keeps the stick/slide/open state of all other nodes, and for the window nodes enumerates
{stick, slide+, slide-, open(shear 0, p 0)} (4^w combinations); each is a linear system in the slip/gap increments.
Admissible = window nodes satisfy their own inequalities (stick |s|<=lim, slide direction, closed p>=0, open g>=0);
other-node violations are counted. Variants: base model and a model without slip->normal coupling (dP/dj = 0).
Usage: diag_c6a_existence.py CASE_INDEX OUT.json [half_window] [post]"""
import itertools
import math
import sys

import numpy as np

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_c3_slopes import lines
from run_v1 import MANIFEST

k, OUT = int(sys.argv[1]), sys.argv[2]
hw = int(sys.argv[3]) if len(sys.argv) > 3 else 1
case = MANIFEST["cases"][k]
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
op = OpeningInterface(ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(lines("refined")[case["id"]], float),
                                                MATERIAL, .5, end_spacing=.0625)))
recs = []
steps, status = op.follow2(law, control="arclength", crack_on_cycle=True, first_load=True, branch_guard=True, ds_max=.002,
                           restart_after_crack=True, release_steps=8, callback=recs.append, max_steps=300)
last = recs[-1]
crack = [e["node"] for e in op.events if e.get("node") is not None]
n, L, E = op.n, op.c.length_scale, op.c.stress_scale
lam = last["lam"]
pt, pg = last["result"].jump.copy(), last["gap"].copy()
op.debonded[:] = last["debonded"]
op.cfac[:] = last["cohesion_factor"]
s_now = op.s0 + op.c.shear_response @ pt + op.Sg @ pg
p_now = op.p0 + op.c.pressure_response @ pt + op.Pg @ pg
cfac = op.cfac * ~op.debonded
strength_now = law.cohesion * cfac + law.friction * np.maximum(p_now, 0)
open_now = pg > 1e-12 * L
slide_now = (np.abs(s_now) >= lam * strength_now * (1 - 1e-9)) & ~open_now
center = crack[-1] if crack else int(np.argmin(p_now))
win = [i for i in range(center - hw, center + hw + 1) if 0 <= i < n]


def solve(states, decouple):
    S, Sg = op.c.shear_response, op.Sg
    P = np.zeros_like(op.c.pressure_response) if decouple else op.c.pressure_response
    Pg = op.Pg
    A = np.zeros((2 * n, 2 * n))
    b = np.zeros(2 * n)
    for i in range(n):
        st = states[i]
        if st == "open":
            A[i, :n], A[i, n:] = S[i], Sg[i]; b[i] = -s_now[i]          # shear = 0
            A[n + i, :n], A[n + i, n:] = P[i], Pg[i]; b[n + i] = -p_now[i]  # compression = 0
        else:
            A[n + i, n + i] = 1.; b[n + i] = -pg[i]                       # gap = 0 (closed)
            if st == "stick":
                A[i, i] = 1.                                               # no slip increment
            else:
                sg = 1. if st == "slide+" else -1.
                # s = sg * lam * (c cfac + tan(phi) p)   (linear; p > 0 checked afterwards)
                A[i, :n] = S[i] - sg * lam * law.friction * P[i]
                A[i, n:] = Sg[i] - sg * lam * law.friction * Pg[i]
                b[i] = -(s_now[i] - sg * lam * (law.cohesion * cfac[i] + law.friction * p_now[i]))
    try:
        x = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        return None
    dj, dg = x[:n], x[n:]
    s = s_now + S @ dj + Sg @ dg
    p = p_now + P @ dj + Pg @ dg
    g = pg + dg
    lim = lam * (law.cohesion * cfac + law.friction * np.maximum(p, 0))
    viol = []
    for i in range(n):
        st = states[i]
        tolp = 1e-8 * E
        if st == "open":
            ok = g[i] >= -1e-10 * L
        else:
            ok = p[i] >= -tolp
            if st == "stick":
                ok &= abs(s[i]) <= lim[i] + tolp
            elif st == "slide+":
                ok &= dj[i] <= 1e-14 * L      # shear on side A opposes the slip increment
            else:
                ok &= dj[i] >= -1e-14 * L
        if not ok:
            viol.append(i)
    return dict(viol_window=[i for i in viol if i in win], viol_other=len([i for i in viol if i not in win]),
                p_window=[float(p[i]) for i in win], g_window=[float(g[i]) for i in win], dj_window=[float(dj[i]) for i in win])


POST = len(sys.argv) > 4 and sys.argv[4] == "post"
if POST:
    # post-crack question: the window centre loses its cohesion (crack), lambda unchanged -> any admissible state?
    op.debonded[center] = True
    op.cfac[center] = 0.
    cfac = op.cfac * ~op.debonded
base = ["open" if open_now[i] else ("slide+" if slide_now[i] and s_now[i] > 0 else "slide-" if slide_now[i] else "stick") for i in range(n)]
out = dict(case=case["id"], post_crack=POST, status=status, F=1 / lam, window=win, crack_events=op.events, base_states=[base[i] for i in win], variants={})
for decouple in (False, True):
    rows = []
    for combo in itertools.product(("stick", "slide+", "slide-", "open"), repeat=len(win)):
        st = list(base)
        for i, c_ in zip(win, combo):
            st[i] = c_
        r = solve(st, decouple)
        if r is not None:
            rows.append(dict(combo=list(combo), **r))
    adm = [r for r in rows if not r["viol_window"]]
    adm_all = [r for r in adm if r["viol_other"] == 0]
    key = "no_slip_normal_coupling" if decouple else "base"
    out["variants"][key] = dict(combos=len(rows), admissible_window=len(adm), admissible_all=len(adm_all),
                                admissible=[r for r in adm][:20], best_other=min((r["viol_other"] for r in adm), default=None))
    print(key, "combos", len(rows), "admissible(window)", len(adm), "admissible(all nodes)", len(adm_all),
          [(r["combo"], r["viol_other"]) for r in adm][:6])
write_json(OUT, out)
print(case["id"], status, "F", 1 / lam, "window", win, "base", [base[i] for i in win], "cracks", crack)
