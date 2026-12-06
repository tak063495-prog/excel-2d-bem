"""Diagnostic (small): does OpeningInterface.pivot_solve find an admissible state at fixed lambda right after the
crack (state taken as in diag_c6a_existence.py)? Usage: diag_c6c_pivot.py CASE_INDEX OUT.json"""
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
case = MANIFEST["cases"][k]
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
op = OpeningInterface(ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(lines("refined")[case["id"]], float),
                                                MATERIAL, .5, end_spacing=.0625)))
recs = []
op.follow2(law, control="arclength", crack_on_cycle=True, first_load=True, branch_guard=True, ds_max=.002,
           restart_after_crack=True, release_steps=8, callback=recs.append, max_steps=300)
last = recs[-1]
crack = [e["node"] for e in op.events if e.get("node") is not None]
pt, pg, lam = last["result"].jump.copy(), last["gap"].copy(), last["lam"]
res = dict(case=case["id"], F=1 / lam, crack=crack, trials=[])
for post in (False, True):
    op.debonded[:] = last["debonded"]
    op.cfac[:] = last["cohesion_factor"]
    op.force_open[:] = False
    if post and crack:
        op.debonded[crack[-1]] = True
        op.cfac[crack[-1]] = 0.
    for dl in (0., -1e-4 * lam, 1e-4 * lam, 1e-3 * lam):
        r = op.pivot_solve(law, pt, pg, lam + dl)
        ok = None
        if r is not None:
            rr, gap = op.finish(law, pt, pg, r[0], lam + dl)
            ok = dict(converged=bool(rr.report["converged"]), slide=int(r[1].sum()), open=int(r[2].sum()),
                      report={kk: rr.report[kk] for kk in ("boundary_relative", "constitutive_relative", "penetration_relative", "tension_relative", "open_traction_relative")})
        info = dict(getattr(op, "pivot_info", {}))
        res["trials"].append(dict(post_crack=post, F=1 / (lam + dl), found=r is not None, check=ok, pivot_info=info))
        print("post" if post else "pre ", "F", round(1 / (lam + dl), 6), "found", r is not None, ok, info)
write_json(OUT, res)
