"""C2f: planar cut Case1 / Case4 with follow2 pseudo-arc-length and cohesive-zone softening of the
cohesion of opened nodes over gc (continuous strength at opening). Model change, reported separately;
rigid-wedge LE (no tension cut-off) stays the upper reference.  Usage: run_c2f_cohesive_zone.py OUT.json
"""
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
from run_v1 import MANIFEST

OUT = sys.argv[1]
if os.path.exists(OUT):
    raise SystemExit("exists")
line = np.array([[6., 10.], [16., 4.]])
theta = math.atan2(6., 10.)
L = float(np.linalg.norm(line[1] - line[0]))
W = MATERIAL["gamma"] * 12.
res = {}
with threadpool_limits(limits=4):
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    op = OpeningInterface(closed)
    for k, label in ((0, "Case1_c_phi"), (3, "Case4_c_phi")):
        c, phi = MANIFEST["cases"][k]["c"], MANIFEST["cases"][k]["phi_deg"]
        tp = math.tan(math.radians(phi))
        ref = (c * L + tp * W * math.cos(theta)) / (W * math.sin(theta))
        runs = []
        CZ = bool(os.environ.get("C2F_CZ"))
        GUARD = bool(os.environ.get("C2F_GUARD"))  # run3: + loading-branch guard  # run2+: continuous cz form + CHKS smoothing continuation
        for gc in ((1e-3, 1e-2) if CZ else (1e-3, 1e-4)):
            t0 = time.time()
            steps, status = op.follow2(Coulomb(c, tp), control="arclength", gc=gc, max_steps=500, cz=CZ,
                                       mu_path=(1e-6, 1e-8) if CZ else (), branch_guard=GUARD,
                                       gap_weight=float(os.environ.get("C2F_GAPW", "1")))
            recs = [record(closed, s) for s in steps]
            s = summary(recs, status)
            if recs:
                kp = int(np.argmax([r["F"] for r in recs]))
                s["at_peak"] = dict(step=kp, sliding=recs[kp]["sliding_nodes"], open=recs[kp]["open_nodes"],
                                    mean_slip_m=recs[kp]["mean_slip_m"], max_force_rel=recs[kp]["max_force_rel"])
            s["F_max_rel_to_LE"] = None if s.get("F_max") is None else s["F_max"] / ref - 1
            fails = {}
            for f in op.failures:
                fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
            runs.append(dict(gc_m=gc, summary=s, failure_counts=fails, seconds=time.time() - t0, steps=recs))
            print(f"{label} gc={gc}: {status} Fmax={s.get('F_max')} LE={ref:.6f} rel={s['F_max_rel_to_LE']} steps={s.get('steps')} "
                  f"slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} m={s.get('mean_slip_m')} "
                  f"at_peak={s.get('at_peak')} force_end={s.get('max_force_rel_end')} fails={fails} t={time.time() - t0:.1f}s", flush=True)
            res[label] = dict(LE_upper_reference=ref, runs=runs)
            write_json(OUT, res)
