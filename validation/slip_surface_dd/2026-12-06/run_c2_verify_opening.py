"""Verification of OpeningInterface path following (tension cut-off added).

(a) Straight block (analytic F = 1.400).
(b) Planar cut (crest (6,10) to toe (16,4), theta = 30.96 deg), c = 0: exact whole-surface limit
    F = tan(phi)/tan(theta) for a rigidly translating wedge, independent of the normal-stress
    distribution and of any opened part (phi = 5, 25, 35 deg).
(c) Planar cut with the Case1 / Case4 c, phi: rigid-wedge limit equilibrium (LE) without tension
    cut-off is an upper reference; with opening the elastic solution may lose cohesion on opened
    nodes, so F <= LE is expected and the opened length is reported.
Output c2-verify-opening.json (c1-verify.json is the closed-interface run, kept).
Optional argv[1]: output name (re-checks write a NEW file, e.g. c2-verify-opening-recheck1.json).
"""
import math
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_c import force_balance, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_v1 import MANIFEST
from test_contact import LAW, block_model

OUT = sys.argv[1] if len(sys.argv) > 1 else "c2-verify-opening.json"
MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]


def record(problem, rec):
    res = rec["result"]
    force = force_balance(problem, res)
    mx = max(f["relative_error"] for f in force)
    return dict(F=rec["F"], mean_slip_m=rec["mean_slip_m"], max_slip_m=rec["max_slip_m"], max_gap_m=rec["max_gap_m"],
                sliding_nodes=rec["sliding_nodes"], open_nodes=rec["open_nodes"], nodes=rec["nodes"],
                newton_iterations=rec["newton_iterations"], contact=res.report, max_force_rel=mx,
                accepted_force_1e_7=bool(res.report["converged"] and mx <= 1e-7))


def summary(recs, status):
    if not recs:
        return dict(status=status, F_limit=None)
    Fs = [r["F"] for r in recs]
    k = int(np.argmax(Fs))
    last = recs[-1]
    return dict(status=status, F_limit=Fs[k] if status == "PEAK" else last["F"], F_max=Fs[k], F_last=last["F"],
                steps=len(recs), sliding=last["sliding_nodes"], open=last["open_nodes"], nodes=last["nodes"],
                mechanism=last["sliding_nodes"] + last["open_nodes"] == last["nodes"], mean_slip_m=last["mean_slip_m"],
                max_force_rel_end=last["max_force_rel"], accepted_steps=sum(r["accepted_force_1e_7"] for r in recs))


def modes(closed, law, label, ref=None, **kw):
    op = OpeningInterface(closed)
    out = {}
    for mode in ("displacement", "arclength"):
        t0 = time.time()
        steps, status = op.follow(law, mode=mode, **kw)
        recs = [record(closed, s) for s in steps]
        s = summary(recs, status)
        s["rel_to_reference"] = None if ref is None or s["F_limit"] is None else s["F_limit"] / ref - 1
        out[mode] = dict(summary=s, steps=recs, seconds=time.time() - t0)
        print(f"{label} {mode}: {status} F={s['F_limit']} ref={ref} rel={s['rel_to_reference']} steps={s.get('steps')} "
              f"slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} force_end={s.get('max_force_rel_end')} "
              f"t={out[mode]['seconds']:.1f}s", flush=True)
    return out


def main():
    res = dict(planar=[])
    driving = 4.
    model, sn = block_model(0, driving)
    up = model["regions"][0]
    up["boundary_conditions"][1]["type"] = list("tt")
    up["boundary_conditions"][1]["values"] = [driving, sn]
    a = LAW.strength(-sn) / driving
    res["block"] = dict(analytic_F=a, **modes(ClosedInterface(model), LAW, "block", a))
    write_json(OUT, res)
    x0 = 6.
    line = np.array([[x0, 10.], [16., 4.]])
    theta = math.atan2(6., 16. - x0)
    t0 = time.time()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    res["planar_build_s"] = time.time() - t0
    L = float(np.linalg.norm(line[1] - line[0]))
    W = MATERIAL["gamma"] * .5 * (10 - x0) * 6.
    for c, phi, label in ((0., 5., "c0_phi5"), (0., 25., "c0_phi25"), (0., 35., "c0_phi35"),
                          (MANIFEST["cases"][0]["c"], MANIFEST["cases"][0]["phi_deg"], "Case1_c_phi"),
                          (MANIFEST["cases"][3]["c"], MANIFEST["cases"][3]["phi_deg"], "Case4_c_phi")):
        tp = math.tan(math.radians(phi))
        ref = (c * L + tp * W * math.cos(theta)) / (W * math.sin(theta))
        r = dict(label=label, c=c, phi_deg=phi, theta_deg=math.degrees(theta), L_m=L, W_kN_m=W,
                 reference_F=ref, reference_kind="exact (c=0)" if c == 0 else "rigid-wedge LE without tension cut-off (upper reference)",
                 **modes(closed, Coulomb(c, tp), f"planar {label}", ref))
        res["planar"].append(r)
        write_json(OUT, res)


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()
