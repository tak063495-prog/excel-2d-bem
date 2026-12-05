"""Item 2: Case3 sticking at the search-range edges and floor.

For each range/floor variant (inputs.json case3_range_variants) the 0.5 m grid with
reach 6 is searched for Case3 (and Case1 as a non-sticking contrast). Reported per
variant: ratio, entry/exit, minimum depth, whether each lies on a range limit, and the
RPFEM upper-witness weighted distance. A depth-limited sweep (floor 0..3.5 m) and the
yield-excess fraction of the elastic field explain the preference for deep paths.
"""
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import CONFIG_B, FieldCache, write_json
from elasticbem.slip_surface_dd.geometry import surface_graph
from run_b1_search import SOLVE_SECONDS, rpfem_distance, solve, timed_search
from run_v1 import CONFIG, MANIFEST, slope_model

GRID, REACH = .5, 6


def flags(line, entry, exit_, floor):
    tol = 1e-9
    return dict(entry_at_lower=abs(line[0, 0] - entry[0]) < tol, entry_at_upper=abs(line[0, 0] - entry[1]) < tol,
                exit_at_lower=abs(line[-1, 0] - exit_[0]) < tol, exit_at_upper=abs(line[-1, 0] - exit_[1]) < tol,
                on_lowest_level=abs(line[:, 1].min() - (floor + GRID)) < tol)


def run():
    cache = FieldCache(*solve(slope_model(.5)))
    rows = []
    for index in (2, 0):
        case = MANIFEST["cases"][index]
        c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
        variants = list(CONFIG_B["case3_range_variants"])
        variants += [dict(label=f"wide ranges, floor {f} m", entry_x_m=[.5, 10], exit_x_m=[12, 19.5], floor_m=f)
                     for f in (3.5,)]
        for v in variants:
            graph, result, timing = timed_search(lambda: surface_graph(
                CONFIG["slope_ground_m"], GRID, v["entry_x_m"], v["exit_x_m"], floor=v["floor_m"],
                max_slope=2., reach=REACH, sample_spacing=GRID), cache, c, tanphi)
            line = graph.points[list(result.nodes)]
            row = dict(id=case["id"], variant=v, ratio=result.ratio, rel_espfem=result.ratio / case["espfem"] - 1,
                       line_m=line, entry_m=line[0], exit_m=line[-1], min_y_m=float(line[:, 1].min()),
                       rpfem_weighted_distance_m=rpfem_distance(index, line), timing=timing,
                       **flags(line, v["entry_x_m"], v["exit_x_m"], v["floor_m"]))
            rows.append(row)
            print(f"{case['id']} {v['label']}: R={result.ratio:.5f} entry={line[0]} exit={line[-1]} "
                  f"miny={row['min_y_m']} dist={row['rpfem_weighted_distance_m']:.2f}", flush=True)
    # yield excess of the elastic field on a 0.5 m interior grid
    xs, ys = np.meshgrid(np.arange(.25, 20, .5), np.arange(.25, 10, .5))
    pts = np.c_[xs.ravel(), ys.ravel()]
    ground = np.interp(pts[:, 0], *np.asarray(CONFIG["slope_ground_m"]).T)
    pts = pts[pts[:, 1] < ground - .2]
    s = cache(pts)
    centre, radius = (s[:, 0, 0] + s[:, 1, 1]) / 2, np.hypot((s[:, 0, 0] - s[:, 1, 1]) / 2, s[:, 0, 1])
    excess = {}
    for case in MANIFEST["cases"]:
        phi = math.radians(case["phi_deg"])
        # Mohr-Coulomb (compression negative): radius > c cos(phi) - centre sin(phi)
        over = radius > case["c"] * math.cos(phi) - centre * math.sin(phi)
        excess[case["id"]] = dict(fraction=float(over.mean()),
                                  fraction_below_y2=float(over[pts[:, 1] < 2].mean()),
                                  fraction_x_lt_4=float(over[pts[:, 0] < 4].mean()))
    print("yield-excess fraction", excess, flush=True)
    write_json("b2-case3-ranges.json", dict(grid_m=GRID, reach=REACH, rows=rows, elastic_yield_excess=excess,
                                            stress=cache.report(), elastic_solve_s=SOLVE_SECONDS))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run()
