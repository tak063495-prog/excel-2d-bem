"""Verification of the path-following solver (slip_surface_dd.path).

(a) Straight horizontal block of 2026-12-05 run_v4.manufactured (load-controlled top traction):
    analytic whole-surface limit F = strength(sigma_n)/driving = 1.400.
(b) Planar cut through the Case slope (crest point (x0, 10) to toe (16, 4)): rigid translation
    along the plane is admissible with zero normal jump, so the whole-surface limit equals the
    rigid-wedge limit equilibrium F = (c L + tan(phi) W cos(theta)) / (W sin(theta)) provided
    no node goes into tension. Both displacement and arc-length control are run.
Output c1-verify.json.
"""
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_c import step_record, summarize, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.path import follow
from run_v1 import MANIFEST
from test_contact import LAW, block_model

MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]


def run_modes(problem, law, label, **kw):
    out = {}
    for mode in ("displacement", "arclength"):
        t0 = time.time()
        steps, status = follow(problem, law, mode=mode, **kw)
        recs = [step_record(problem, s) for s in steps]
        out[mode] = dict(summary=summarize(recs, status), steps=recs, seconds=time.time() - t0)
        s = out[mode]["summary"]
        print(f"{label} {mode}: {status} F={s.get('F_limit')} steps={s.get('steps')} sliding={s.get('sliding_at_limit')}/"
              f"{s.get('nodes')} force={s.get('max_force_rel_at_end')} t={out[mode]['seconds']:.1f}s", flush=True)
    return out


def main():
    res = {}
    driving = 4.
    model, sn = block_model(0, driving)
    up = model["regions"][0]
    up["boundary_conditions"][1]["type"] = list("tt")
    up["boundary_conditions"][1]["values"] = [driving, sn]
    analytic = LAW.strength(-sn) / driving
    res["block"] = dict(analytic_F=analytic, **run_modes(ClosedInterface(model), LAW, "block"))
    res["planar"] = []
    for x0, index in ((6., 0), (6., 3)):
        case = MANIFEST["cases"][index]
        law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
        line = np.array([[x0, 10.], [16., 4.]])
        L = float(np.linalg.norm(line[1] - line[0]))
        theta = math.atan2(6., 16. - x0)
        area = .5 * abs((10 - x0) * (4 - 10) - (16 - x0) * 0.)  # triangle (x0,10),(10,10),(16,4)
        W = MATERIAL["gamma"] * area
        le = (case["c"] * L + law.friction * W * math.cos(theta)) / (W * math.sin(theta))
        t0 = time.time()
        problem = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
        build = time.time() - t0
        r = dict(case=case["id"], line_m=line, L_m=L, theta_deg=math.degrees(theta), wedge_area_m2=area, W_kN_m=W,
                 rigid_LE_F=le, build_s=build, **run_modes(problem, law, f"planar {case['id']} x0={x0}", max_steps=300))
        for mode in ("displacement", "arclength"):
            f = r[mode]["summary"].get("F_limit")
            r[mode]["summary"]["rel_to_rigid_LE"] = None if f is None else f / le - 1
        print(f"  rigid LE F={le:.6f}", flush=True)
        res["planar"].append(r)
        write_json("c1-verify.json", res)
    write_json("c1-verify.json", res)


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()
