"""Items 1, 4 and the local slip-line refinement (2026-12-05b).

Modes
  slope-sweep    : grid x reach sensitivity of the elastic stress-ratio search, Case1-4
  footing-sweep  : same for the strip footing (q/c), BEM mesh x grid x reach
  slope-refine   : global search, then banded re-search on halved grids around the path
  footing-refine : the same for the footing

Ratio (all modes): R = sum_e sum_q w_eq (c + tan(phi) max(sigma_n,0)) / sum_e sum_q w_eq tau_signed,
with sigma_n, tau the *elastic* BEM stresses (gravity only for slopes, unit strip
pressure for the weightless footing) at Gauss points of the path edges and the
original (unreduced) c, tan(phi). It is not a force/moment-equilibrium Fs.
"""
import argparse
import json
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import CONFIG_B, CORNERS, FieldCache, HERE, PRIOR, cached_graph_stress, dense_ratio, mean_distance, write_json
from elasticbem.model import solve_model
from elasticbem.slip_surface_dd.geometry import polygon_region, surface_graph
from run_v1 import CONFIG, MANIFEST, slope_model
from run_v6 import upper_jumps

COMPOSITE = {"on": False}  # --composite: sub-segment Gauss rule (sample spacing = grid)
FOOTING_CORNERS = [[-.5, 0.], [.5, 0.]]
RPFEM = json.loads((PRIOR / "rpfem-reference/provenance.json").read_text())
PRANDTL = 2 + math.pi


def rpfem_top(index):
    ref = RPFEM[index]
    fs, edges, weights = upper_jumps(PRIOR / "rpfem-reference" / f"{ref['id']}-witness_upper.bin",
                                     ref["witness_sha256"])
    positive = weights > 0
    top = positive & (weights >= np.quantile(weights[positive], .9))
    return edges[top].mean(axis=1), weights[top]


def rpfem_distance(index, line, _memo={}):
    if index not in _memo:
        _memo[index] = rpfem_top(index)
    points, weights = _memo[index]
    return float(np.average(mean_distance(points, line), weights=weights))


SOLVE_SECONDS = []


def solve(model):
    start = time.time()
    regions, u, t, report = solve_model(model)
    if not report["converged"]:
        raise RuntimeError(report)
    SOLVE_SECONDS.append(time.time() - start)
    return regions[0], u[0], t[0]


def timed_search(graph_fn, cache, c, tanphi):
    """Return (graph, result, timing) with graph build, stress and DP wall seconds."""
    t0 = time.time()
    graph = graph_fn()
    t1 = time.time()
    stress = cached_graph_stress(graph, cache)
    t2 = time.time()
    result = graph.minimize(stress, c, tanphi)
    t3 = time.time()
    return graph, result, dict(graph_build_s=t1 - t0, stress_eval_s=t2 - t1, dp_search_s=t3 - t2)


def footing_model(half_width, spacing, half_footing=.5):
    boundary = [(-half_width, -half_width), (half_width, -half_width), (half_width, 0),
                (half_footing, 0), (-half_footing, 0), (-half_width, 0)]
    conditions = [("uu", [0, 0]), ("ut", [0, 0]), ("tt", [0, 0]),
                  ("tt", [0, -1]), ("tt", [0, 0]), ("ut", [0, 0])]
    region, _ = polygon_region("footing", boundary, conditions, dict(E=14000, nu=.3), spacing)
    return dict(dimension=2, state="plane_strain", solver=dict(backend="dense"), regions=[region])


def sampling(grid, footing=False, spacing=None):
    """Composite rule options; sub-segment length = spacing (refinement config) or the grid."""
    if not COMPOSITE["on"]:
        return {}
    extra = dict(singular_points=FOOTING_CORNERS) if footing else {}
    return dict(sample_spacing=spacing or grid, **extra)


def suffix():
    return "-composite" if COMPOSITE["on"] else ""


def path_record(graph, result, cache, c, tanphi, extra):
    line = graph.points[list(result.nodes)]
    return dict(ratio=result.ratio, resistance=result.resistance, driving=result.driving,
                dense_reintegrated_ratio=dense_ratio(line, cache, c, tanphi),
                line_m=line, vertex_count=len(line), min_y_m=float(line[:, 1].min()),
                entry_m=line[0], exit_m=line[-1], edges=len(graph.edges), vertices=len(graph.points),
                **extra)


def slope_sweep():
    cache = FieldCache(*solve(slope_model(CONFIG_B["slope_mesh_spacing_m"])))
    rows = []
    for grid in CONFIG_B["slope_search_grid_m"]:
        for reach in CONFIG_B["slope_reach_columns"][str(grid)]:
            start = time.time()
            t0 = time.time()
            if COMPOSITE["on"] and (grid * reach > 3.01 or (grid < .3 and reach > 4)):
                continue  # composite sweep: representative subset
            graph = surface_graph(CONFIG["slope_ground_m"], grid, CONFIG["entry_x_m"], CONFIG["exit_x_m"],
                                  max_slope=CONFIG_B["max_path_slope"], reach=reach, **sampling(grid, spacing=.5))
            t1 = time.time()
            stress = cached_graph_stress(graph, cache)
            t2 = time.time()
            for index, case in enumerate(MANIFEST["cases"]):
                c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
                t3 = time.time()
                result = graph.minimize(stress, c, tanphi)
                rec = path_record(graph, result, cache, c, tanphi, dict(
                    id=case["id"], grid_m=grid, reach_columns=reach, span_m=grid * reach,
                    timing=dict(graph_build_s=t1 - t0, stress_eval_s_shared_by_4_cases=t2 - t1,
                                dp_search_s=time.time() - t3)))
                rec.update(rel_espfem=rec["ratio"] / case["espfem"] - 1, rel_fem=rec["ratio"] / case["fem"] - 1,
                           in_5pct_band=bool(MANIFEST and _band(index)[0] <= rec["ratio"] <= _band(index)[1]),
                           rpfem_weighted_distance_m=rpfem_distance(index, rec["line_m"]))
                rows.append(rec)
            print(f"grid={grid} reach={reach} edges={len(graph.edges)} t={time.time()-start:.0f}s ratios="
                  f"{[round(r['ratio'], 5) for r in rows[-4:]]}", flush=True)
            write_json(f"b1-slope-sweep{suffix()}.json", dict(sampling=sampling(1.0) and "composite, sub-segment <= 0.5 m, graded at crest/toe",
                                                   stress=cache.report(), elastic_solve_s=SOLVE_SECONDS,
                                                   rows=rows))


def _band(index):
    from run_v1 import POLICY
    return POLICY["cases"][index]["acceptance_range"]


def footing_sweep():
    CORNERS["points"] = FOOTING_CORNERS
    f = CONFIG_B["footing"]
    rows = []
    for domain in f["domains_m"]:
        for mesh in f["mesh_spacing_m"]:
            if domain == 8 and mesh != .25:
                continue  # representative subset for the larger domain
            cache = FieldCache(*solve(footing_model(domain, mesh)))
            ground = [[-domain, 0], [domain, 0]]
            for grid in f["search_grid_m"]:
                for span in f["reach_span_m"]:
                    reach = max(1, int(round(span / grid)))
                    if grid < .1 and span > .5:
                        continue
                    if COMPOSITE["on"] and (mesh == .25 and domain == 4 or (grid < .1 and span > .25)
                                            or (domain == 8 and (grid != .125 or span != .5))):
                        continue  # composite sweep: representative subset (README)
                    start = time.time()
                    graph, result, timing = timed_search(lambda: surface_graph(
                        ground, grid, f["entry_x_m"], f["exit_x_m"], floor=f["floor_m"],
                        max_slope=f["max_path_slope"], reach=reach, **sampling(grid, True, .125)), cache, 1., 0.)
                    rec = path_record(graph, result, cache, 1., 0., dict(
                        domain_half_width_m=domain, mesh_spacing_m=mesh, grid_m=grid,
                        reach_columns=reach, span_m=grid * reach, timing=timing))
                    rec["rel_prandtl"] = rec["ratio"] / PRANDTL - 1
                    rows.append(rec)
                    print(f"domain={domain} mesh={mesh} grid={grid} reach={reach} edges={len(graph.edges)} "
                          f"q/c={rec['ratio']:.5f} dense={rec['dense_reintegrated_ratio']:.5f} "
                          f"t={time.time()-start:.0f}s", flush=True)
                    write_json(f"b4-footing-sweep{suffix()}.json", dict(prandtl=PRANDTL, rows=rows))
            rows.append(dict(domain_half_width_m=domain, mesh_spacing_m=mesh, stress=cache.report(),
                             elastic_solve_s=SOLVE_SECONDS[-1]))
    write_json(f"b4-footing-sweep{suffix()}.json", dict(prandtl=PRANDTL, rows=rows))


def refine(graph0, ground, starts, exits, floor, levels, cache, c, tanphi, max_slope, label, extra_fn=None,
           repeats=3, footing=False, sample_spacing=None):
    """Global path, then banded searches on halved grids; repeat each level until the path stops moving."""
    _, result, timing = timed_search(lambda: graph0, cache, c, tanphi)
    line = graph0.points[list(result.nodes)]
    out = [path_record(graph0, result, cache, c, tanphi, dict(level=0, grid_m=None, repeat=0, timing=timing))]
    if extra_fn:
        out[-1].update(extra_fn(line, result.ratio))
    print(f"{label} level0 R={result.ratio:.6f}", flush=True)
    for level, (grid, halfwidth, span) in enumerate(levels, start=1):
        reach = max(1, int(round(span / grid)))
        for repeat in range(1, repeats + 1):
            start = time.time()
            graph, result, timing = timed_search(lambda: surface_graph(
                ground, grid, starts, exits, floor=floor, max_slope=max_slope,
                reach=reach, band=(line, halfwidth), **sampling(grid, footing, sample_spacing)), cache, c, tanphi)
            new = graph.points[list(result.nodes)]
            moved = (len(new) != len(line)) or not np.allclose(new, line)
            rec = path_record(graph, result, cache, c, tanphi, dict(
                level=level, grid_m=grid, band_halfwidth_m=halfwidth, reach_columns=reach,
                span_m=grid * reach, repeat=repeat, path_changed=moved, seconds=time.time() - start,
                timing=timing))
            if extra_fn:
                rec.update(extra_fn(new, result.ratio))
            out.append(rec)
            print(f"{label} level{level} grid={grid} rep={repeat} edges={len(graph.edges)} R={result.ratio:.6f} "
                  f"dense={rec['dense_reintegrated_ratio']:.6f} t={rec['seconds']:.0f}s", flush=True)
            line = new
            if not moved:
                break
    return out


def slope_refine(cases):
    cfg = CONFIG_B["refine_slope"]
    cache = FieldCache(*solve(slope_model(CONFIG_B["slope_mesh_spacing_m"])))
    g0 = surface_graph(CONFIG["slope_ground_m"], cfg["grid0_m"], CONFIG["entry_x_m"], CONFIG["exit_x_m"],
                       max_slope=CONFIG_B["max_path_slope"], reach=cfg["reach0"],
                       **sampling(cfg["grid0_m"], spacing=cfg["sample_spacing0_m"]))
    path = HERE / f"b1-slope-refine{suffix()}.json"
    results = json.loads(path.read_text()) if path.exists() else {}
    for index, case in enumerate(MANIFEST["cases"]):
        if case["id"] not in cases:
            continue
        c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
        extra = lambda line, ratio, i=index, cs=case: dict(
            rel_espfem=ratio / cs["espfem"] - 1, rel_fem=ratio / cs["fem"] - 1,
            in_5pct_band=bool(_band(i)[0] <= ratio <= _band(i)[1]),
            rpfem_weighted_distance_m=rpfem_distance(i, line))
        results[case["id"]] = refine(g0, CONFIG["slope_ground_m"], CONFIG["entry_x_m"], CONFIG["exit_x_m"], 0,
                                     cfg["levels"], cache, c, tanphi, CONFIG_B["max_path_slope"], case["id"], extra,
                                     sample_spacing=cfg["sample_spacing_m"])
        results["stress_mesh_0.5"] = cache.report()
        results["elastic_solve_s"] = SOLVE_SECONDS
        write_json(f"b1-slope-refine{suffix()}.json", results)


def footing_refine():
    CORNERS["points"] = FOOTING_CORNERS
    f, cfg = CONFIG_B["footing"], CONFIG_B["refine_footing"]
    results = {}
    for mesh in cfg["mesh_spacing_m"]:
        domain = cfg["domain_half_width_m"]
        cache = FieldCache(*solve(footing_model(domain, mesh)))
        ground = [[-domain, 0], [domain, 0]]
        g0 = surface_graph(ground, cfg["grid0_m"], f["entry_x_m"], f["exit_x_m"], floor=f["floor_m"],
                           max_slope=f["max_path_slope"], reach=cfg["reach0"],
                           **sampling(cfg["grid0_m"], True, cfg["sample_spacing0_m"]))
        extra = lambda line, ratio: dict(rel_prandtl=ratio / PRANDTL - 1)
        results[f"mesh_{mesh}"] = dict(stress=None, levels=refine(
            g0, ground, f["entry_x_m"], f["exit_x_m"], f["floor_m"], cfg["levels"], cache, 1., 0.,
            f["max_path_slope"], f"footing mesh={mesh}", extra, footing=True,
            sample_spacing=cfg["sample_spacing_m"]))
        results[f"mesh_{mesh}"]["stress"] = cache.report()
        results[f"mesh_{mesh}"]["elastic_solve_s"] = SOLVE_SECONDS[-1]
        write_json(f"b4-footing-refine{suffix()}.json", dict(prandtl=PRANDTL, domain_half_width_m=domain, results=results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["slope-sweep", "footing-sweep", "slope-refine", "footing-refine"])
    parser.add_argument("--cases", default="Case1,Case2,Case3,Case4")
    parser.add_argument("--composite", action="store_true")
    args = parser.parse_args()
    COMPOSITE["on"] = args.composite
    with threadpool_limits(limits=1):
        {"slope-sweep": slope_sweep, "footing-sweep": footing_sweep,
         "slope-refine": lambda: slope_refine(args.cases.split(",")), "footing-refine": footing_refine}[args.mode]()
