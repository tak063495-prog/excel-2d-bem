"""Planar cut with cohesion (Case1 / Case4 c, phi) using the irreversible tension cut-off
(OpeningInterface.follow(debond=True)): a node whose compression reaches zero loses its cohesion.
Reference: rigid-wedge LE without tension crack (upper reference; F <= LE expected once nodes
debond). Output c2b-planar-debond.json.
"""
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS, record, summary
from run_v1 import MANIFEST


def main():
    x0 = 6.
    line = np.array([[x0, 10.], [16., 4.]])
    theta = math.atan2(6., 16. - x0)
    L = float(np.linalg.norm(line[1] - line[0]))
    W = MATERIAL["gamma"] * .5 * (10 - x0) * 6.
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
    op = OpeningInterface(closed)
    res = []
    for index in (0, 3):
        case = MANIFEST["cases"][index]
        tp = math.tan(math.radians(case["phi_deg"]))
        law = Coulomb(case["c"], tp)
        t0 = time.time()
        steps, status = op.follow(law, mode="displacement", debond=True, max_steps=600)
        recs = [record(closed, s) for s in steps]
        for r, s in zip(recs, steps):
            r["debonded_nodes"] = s["debonded_nodes"]
        s = summary(recs, status)
        le = (case["c"] * L + tp * W * math.cos(theta)) / (W * math.sin(theta))
        s.update(rigid_LE_no_crack=le, rel_to_LE_no_crack=None if s["F_limit"] is None else s["F_limit"] / le - 1,
                 debonded_at_end=int(op.debonded.sum()))
        res.append(dict(case=case["id"], summary=s, events=op.events, steps=recs, seconds=time.time() - t0,
                        debonded_mask=op.debonded.copy()))
        print(f"planar {case['id']} debond: {status} F={s['F_limit']} LE(no crack)={le:.5f} rel={s['rel_to_LE_no_crack']} "
              f"slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} debonded={s['debonded_at_end']} "
              f"events={len(op.events)} force_end={s.get('max_force_rel_end')} t={time.time() - t0:.1f}s", flush=True)
        write_json("c2b-planar-debond.json", res)


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()
