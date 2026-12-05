"""D1: circle / log-spiral fits (entry & exit fixed, least squares) of every candidate line, deviations, and the
elastic stress ratio R (dense re-integration, same rule as 2026-12-05b dense_ratio) on the original and fitted lines.
Usage: run_d1_fit.py [OUT.json]  (refuses an existing OUT)"""
import math
import os
import sys
import time

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "2026-12-05b")]
import numpy as np  # noqa: E402

from common_d import candidates, fit, write_json  # noqa: E402
from common_b import CONFIG_B, FieldCache, dense_ratio  # noqa: E402
from run_b1_search import solve, rpfem_distance  # noqa: E402
from run_v1 import MANIFEST, slope_model  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "d1-fit-lines.json"
if os.path.exists(OUT):
    raise SystemExit(f"{OUT} exists")
t0 = time.time()
cache = FieldCache(*solve(slope_model(CONFIG_B["slope_mesh_spacing_m"])))
t_solve = time.time() - t0
cases = {c["id"]: (i, c) for i, c in enumerate(MANIFEST["cases"])}
rows = []
for cand in candidates():
    i, case = cases[cand["case"]]
    c, tp = case["c"], math.tan(math.radians(case["phi_deg"]))
    t1 = time.time()
    r_orig = dense_ratio(cand["line_m"], cache, c, tp)
    row = dict(case=cand["case"], source=cand["source"], c=c, phi_deg=case["phi_deg"], espfem=case["espfem"], fem=case["fem"],
               original=dict(line_m=cand["line_m"], R_elastic=r_orig, rpfem_weighted_distance_m=rpfem_distance(i, cand["line_m"])),
               fits={})
    for shape, tphi in (("circle", 0.), ("logspiral", tp)):
        f = fit(cand["line_m"], tphi)
        if f is None:
            row["fits"][shape] = None
            continue
        f["R_elastic"] = dense_ratio(f["line_m"], cache, c, tp)
        f["R_rel_espfem"] = f["R_elastic"] / case["espfem"] - 1
        f["rpfem_weighted_distance_m"] = rpfem_distance(i, f["line_m"])
        row["fits"][shape] = f
    row["seconds"] = time.time() - t1
    rows.append(row)
    print(cand["case"], cand["source"], f"R_orig={r_orig:.6f}",
          {s: (None if f is None else dict(R=round(f["R_elastic"], 6), dmax=round(f["dev_orig_to_fit_max_m"], 3),
                                           dmean=round(f["dev_orig_to_fit_mean_m"], 3), dth=round(f["dtheta_deg"], 2)))
           for s, f in row["fits"].items()}, f"{row['seconds']:.0f}s", flush=True)
    write_json(OUT, dict(note=__doc__, elastic_solve_s=t_solve, stress=cache.report(), rows=rows))
