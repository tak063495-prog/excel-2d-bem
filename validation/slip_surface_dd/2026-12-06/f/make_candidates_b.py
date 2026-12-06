"""(b) DP stress-ratio search (b1 global settings: grid 0.5 m, reach 6, composite sampling 0.5 m, max slope 2) restricted
to fixed entry windows x fixed depth floors, the same for all cases; each best line is fitted by a circle (entry/exit fixed,
least squares, common_d.fit). Writes f-candidates-b.json. No K0 (elastic gravity stress as in FEM SRM)."""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "..", "..", "2026-12-05b")
sys.path[:0] = [B, HERE]
import numpy as np
from common_f import WINDOWS, FLOORS, write_json
import common_d
from common_b import CONFIG_B, FieldCache, cached_graph_stress, dense_ratio
from run_b1_search import solve
from elasticbem.slip_surface_dd.geometry import surface_graph
from run_v1 import CONFIG, MANIFEST, slope_model
cfg = CONFIG_B["refine_slope"]
cache = FieldCache(*solve(slope_model(CONFIG_B["slope_mesh_spacing_m"])))
rows = []
for w in WINDOWS:
    for fl in FLOORS:
        t0 = time.time()
        g = surface_graph(CONFIG["slope_ground_m"], cfg["grid0_m"], list(w), CONFIG["exit_x_m"], floor=fl,
                          max_slope=CONFIG_B["max_path_slope"], reach=cfg["reach0"], sample_spacing=cfg["sample_spacing0_m"])
        st = cached_graph_stress(g, cache)
        for case in MANIFEST["cases"]:
            c, tp = case["c"], math.tan(math.radians(case["phi_deg"]))
            res = g.minimize(st, c, tp)
            line = g.points[list(res.nodes)]
            fc = common_d.fit(line, 0.)
            rows.append(dict(id=f"dp-{case['id']}-w{w[0]:g}-{w[1]:g}-f{fl:g}", source="dp-window", case=case["id"], window=w, floor=fl,
                             ratio=res.ratio, dp_line_m=line, dp_min_y_m=float(line[:, 1].min()),
                             circle=None if fc is None else dict(line_m=fc["line_m"], dtheta_deg=fc["dtheta_deg"], centre_m=fc["centre_m"],
                                                                 radius_m=fc["r0_m"], min_y_m=fc["min_y_m"], dev_max_m=fc["dev_orig_to_fit_max_m"])))
            print(rows[-1]["id"], round(res.ratio, 4), "dp min y", round(rows[-1]["dp_min_y_m"], 2),
                  None if fc is None else (round(fc["min_y_m"], 2), round(fc["dev_orig_to_fit_max_m"], 2)), f"{time.time()-t0:.0f}s", flush=True)
        write_json(os.path.join(HERE, "f-candidates-b.json"), dict(rule=__doc__, windows=WINDOWS, floors=FLOORS, rows=rows))
