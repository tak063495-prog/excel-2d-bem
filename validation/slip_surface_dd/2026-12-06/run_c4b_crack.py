"""C4b: planar Case1 / Case4, follow2 pseudo-arc-length with plain tension cut-off and crack_on_cycle
(a bonded node that toggles closed<->open while Newton cycles loses cohesion, friction kept; same step retried).
Usage: run_c4b_crack.py OUT.json [peak_steps]   (refuses an existing OUT)"""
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
PEAK_STEPS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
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
    for k, label in ((3, "Case4_c_phi"), (0, "Case1_c_phi")):
        c, phi = MANIFEST["cases"][k]["c"], MANIFEST["cases"][k]["phi_deg"]
        tp = math.tan(math.radians(phi))
        ref = (c * L + tp * W * math.cos(theta)) / (W * math.sin(theta))
        t0 = time.time()
        steps, status = op.follow2(Coulomb(c, tp), control="arclength", crack_on_cycle=True, max_steps=600,
                                   plateau_steps=PEAK_STEPS)
        recs = [record(closed, s) for s in steps]
        for r, s_ in zip(recs, steps):
            r["debonded_nodes"] = s_["debonded_nodes"]
        s = summary(recs, status)
        if recs:
            kp = int(np.argmax([r["F"] for r in recs]))
            s["at_peak"] = dict(step=kp, sliding=recs[kp]["sliding_nodes"], open=recs[kp]["open_nodes"],
                                mean_slip_m=recs[kp]["mean_slip_m"], max_force_rel=recs[kp]["max_force_rel"])
        s["F_max_rel_to_LE"] = None if s.get("F_max") is None else s["F_max"] / ref - 1
        fails = {}
        for f in op.failures:
            fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
        res[label] = dict(LE_upper_reference=ref, summary=s, events=op.events, failure_counts=fails,
                          seconds=time.time() - t0, steps=recs)
        write_json(OUT, res)
        print(f"{label}: {status} Fmax={s.get('F_max')} LE={ref:.6f} rel={s['F_max_rel_to_LE']} steps={s.get('steps')} "
              f"end slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} at_peak={s.get('at_peak')} "
              f"cracks={len(op.events)} force_end={s.get('max_force_rel_end')} fails={fails} t={time.time() - t0:.1f}s", flush=True)
