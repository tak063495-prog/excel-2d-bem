"""C2e: path following v2 (OpeningInterface.follow2: pseudo-arc-length with slip/F-scaled psi and gap
increments, node (toe) displacement control, mean-slip control; optional unknown scaling) on the block and
the planar cut (c = 0 exact; Case1 / Case4 c, phi with rigid-wedge LE as an upper reference).
Usage: python run_c2e_follow2.py OUT.json [labels...]   (never overwrites: refuses an existing OUT)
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
from test_contact import LAW, block_model

OUT = sys.argv[1]
ONLY = set(sys.argv[2:])
VARIANTS_C0 = [("arclength", False, False), ("arclength", False, True), ("node", False, False), ("mean", False, False)]
VARIANTS_C = [("arclength", False, False), ("arclength", True, False), ("arclength", True, True),
              ("node", True, False), ("node", False, False), ("mean", True, False)]
if os.environ.get("C2E_FLOOR"):  # run2: stagnation floor acceptance variants only
    VARIANTS_C0 = [("arclength", False, "floor")]
    VARIANTS_C = [("arclength", False, "floor"), ("arclength", True, "floor")]


def run(closed, law, label, ref, res, cohesive):
    op = OpeningInterface(closed)
    out = []
    for control, debond, scale in (VARIANTS_C if cohesive else VARIANTS_C0):
        t0 = time.time()
        steps, status = op.follow2(law, control=control, debond=debond, unknown_scale=scale is True,
                                   floor_accept=scale == "floor", max_steps=400)
        recs = [record(closed, s) for s in steps]
        for r, s in zip(recs, steps):
            r["psi"] = s["psi"]
        s = summary(recs, status)
        s["rel_to_reference"] = None if s["F_limit"] is None else s["F_limit"] / ref - 1
        s["F_max_rel_to_reference"] = None if s.get("F_max") is None else s["F_max"] / ref - 1
        fails = {}
        for f in op.failures:
            fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
        out.append(dict(control=control, debond=debond, unknown_scale=scale, summary=s, events=op.events,
                        failure_counts=fails, seconds=time.time() - t0, steps=recs))
        print(f"{label} {control} debond={debond} scale={scale}: {status} Fmax={s.get('F_max')} ref={ref:.6f} "
              f"rel={s['F_max_rel_to_reference']} steps={s.get('steps')} slide/open/n={s.get('sliding')}/{s.get('open')}/"
              f"{s.get('nodes')} m={s.get('mean_slip_m')} force_end={s.get('max_force_rel_end')} events={len(op.events)} "
              f"fails={fails} t={time.time() - t0:.1f}s", flush=True)
        res[label] = dict(reference_F=ref, runs=out)
        write_json(OUT, res)


def main():
    if os.path.exists(OUT):
        raise SystemExit(f"{OUT} exists; choose a new name")
    res = {}
    if not ONLY or "block" in ONLY:
        driving = 4.
        model, sn = block_model(0, driving)
        up = model["regions"][0]
        up["boundary_conditions"][1]["type"] = list("tt")
        up["boundary_conditions"][1]["values"] = [driving, sn]
        run(ClosedInterface(model), LAW, "block", LAW.strength(-sn) / driving, res, False)
    line = np.array([[6., 10.], [16., 4.]])
    theta = math.atan2(6., 10.)
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    L = float(np.linalg.norm(line[1] - line[0]))
    W = MATERIAL["gamma"] * .5 * 4. * 6.
    for c, phi, label in ((0., 35., "c0_phi35"), (MANIFEST["cases"][0]["c"], MANIFEST["cases"][0]["phi_deg"], "Case1_c_phi"),
                          (MANIFEST["cases"][3]["c"], MANIFEST["cases"][3]["phi_deg"], "Case4_c_phi")):
        if ONLY and label not in ONLY:
            continue
        tp = math.tan(math.radians(phi))
        ref = (c * L + tp * W * math.cos(theta)) / (W * math.sin(theta))
        run(closed, Coulomb(c, tp), label, ref, res, c > 0)


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()
