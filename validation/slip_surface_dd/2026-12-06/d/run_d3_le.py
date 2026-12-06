"""D3: rigid-body limit analyses on every candidate (d1-fit-lines.json): Spencer (force+moment, any shape) on the
original line, the fitted circle and the fitted log-spiral; Bishop simplified on the circle (reference); overall
moment balance about the circle centre with Spencer's base forces (check); log-spiral kinematic upper bound with the
consistent reduced angle phi_F through the same entry/exit, at the fitted sweep and minimised over the sweep.
Usage: run_d3_le.py [OUT.json]"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from common_d import write_json  # noqa: E402
from le_d import bishop, moment_check, spencer, ub_spiral  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "d3-le.json"
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists")
d1 = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1-fit-lines.json")))
rows = []
strip = lambda r: None if r is None else {k: v for k, v in r.items() if k not in ("N", "col")}
for r in d1["rows"]:
    t0 = time.time()
    c, tp = r["c"], math.tan(math.radians(r["phi_deg"]))
    out = dict(case=r["case"], source=r["source"], espfem=r["espfem"], fem=r["fem"])
    out["spencer_original"] = strip(spencer(np.asarray(r["original"]["line_m"]), c, tp))
    fc, fs = r["fits"]["circle"], r["fits"]["logspiral"]
    if fc:
        bi = bishop(np.asarray(fc["line_m"]), fc["centre_m"], c, tp)
        sp = spencer(np.asarray(fc["line_m"]), c, tp, F0=bi["F"] if bi else 1.)
        out["spencer_circle"] = strip(sp)
        out["moment_balance_circle_centre_rel"] = None if sp is None else moment_check(sp, fc["centre_m"], c, tp)
        out["bishop_circle_reference"] = bishop(np.asarray(fc["line_m"]), fc["centre_m"], c, tp)
    if fs:
        out["spencer_logspiral"] = strip(spencer(np.asarray(fs["line_m"]), c, tp))
        L = np.asarray(fs["line_m"])
        out["ub_logspiral_phiF_fitted_sweep"] = ub_spiral(L[0], L[-1], c, tp, dth=math.radians(fs["dtheta_deg"]))
        out["ub_logspiral_phiF_min_over_sweep"] = ub_spiral(L[0], L[-1], c, tp)
    out["seconds"] = time.time() - t0
    rows.append(out)
    g = lambda k: None if not out.get(k) else round(out[k]["F"], 5)
    print(r["case"], r["source"], "Spencer orig/circ/spiral", g("spencer_original"), g("spencer_circle"), g("spencer_logspiral"),
          "Bishop", g("bishop_circle_reference"), "UB fit/min", g("ub_logspiral_phiF_fitted_sweep"), g("ub_logspiral_phiF_min_over_sweep"),
          f"{out['seconds']:.0f}s", flush=True)
    write_json(OUT, dict(note=__doc__, rows=rows))
