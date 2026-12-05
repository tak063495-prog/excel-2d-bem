"""Item 5: V4 fixed-cut trials, V5 re-search and V6 gate with the reach-6 search.

Search graph: 0.5 m grid, reach 6 (3 m span), composite edge rule (sub-segments <= 1 m, graded at
the crest/toe corners), V1 entry/exit ranges, BEM mesh 0.5 m.
Contact panels: --spacing (default 0.5 m) with optional --end-spacing grading toward the
cut ends (item 3). The PR16 gate (assess_srm) is applied unchanged; Fs stays null unless
a connected accepted history exists.
"""
import argparse
import json
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import HERE, FieldCache, parallel_stress, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model, surface_graph
from elasticbem.slip_surface_dd.iteration import iterate_surface
from elasticbem.slip_surface_dd.srm import continue_strength
from elasticbem.srm_acceptance import assess_srm, reference_comparison
from run_b1_search import SOLVE_SECONDS, rpfem_distance, solve, timed_search
from run_v1 import CONFIG, MANIFEST, POLICY, slope_model

MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]
INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]


def run(cases, spacing, end_spacing, iterations, factor_of_ratio=None, tag=""):
    cache = FieldCache(*solve(slope_model(.5)))
    ground = CONFIG["slope_ground_m"]
    t0 = time.time()
    graph = surface_graph(ground, .5, CONFIG["entry_x_m"], CONFIG["exit_x_m"], max_slope=2., reach=6,
                          sample_spacing=1.)
    build_s = time.time() - t0
    refine_path = HERE / "b1-slope-refine.json"
    refined = json.loads(refine_path.read_text()) if refine_path.exists() else {}
    out_path = HERE / f"b5-v5-v6{tag}.json"
    out = json.loads(out_path.read_text()) if out_path.exists() else dict(rows=[])
    out.update(contact_spacing_m=spacing, contact_end_spacing_m=end_spacing, search=dict(grid_m=.5, reach=6))
    for index in cases:
        case = MANIFEST["cases"][index]
        c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
        timing = dict(elastic_solve_s=SOLVE_SECONDS[0], graph_build_s=build_s)
        _, result, t = timed_search(lambda: graph, cache, c, tanphi)
        timing.update(stress_eval_s=t["stress_eval_s"], dp_search_s=t["dp_search_s"])
        nodes = result.nodes
        line = graph.points[list(nodes)]
        law = Coulomb(c, tanphi)
        build = lambda cut: cut_model(MANIFEST["vertices"], CONDITIONS, cut, MATERIAL, spacing,
                                      end_spacing=end_spacing)
        # V4 on the improved fixed cut
        t1 = time.time()
        factors = np.linspace(INITIAL[index], max(INITIAL[index] + .1, result.ratio * 1.1), 8)
        problem = ClosedInterface(build(line))
        history = continue_strength(problem, law, factors)
        timing["v4_contact_s"] = time.time() - t1
        first = history[0]
        diag = [trial.diagnostics() for trial in history]
        shear, normal = np.abs(first.result.shear), np.asarray(first.result.compression)
        significant = shear > 1e-8
        onset = float(np.min(law.strength(normal[significant]) / shear[significant]))
        # NOTE (2026-12-05b review): on sliding nodes of the first trial |shear| = strength/F, so this
        # "onset" equals the first trial factor (circular). The bonded first-slip factor is recorded by
        # run_b5_onset.py. --factor-of-ratio k runs V5 at F = k * elastic R (near-limit redistribution).
        factor = max(INITIAL[index], 1.05 * onset) if factor_of_ratio is None else factor_of_ratio * result.ratio
        # V5 re-search under redistributed stresses
        t2 = time.time()
        status, steps = iterate_surface(graph, nodes, ground, build, law, factor, guard=.05,
                                        max_iterations=iterations, exploratory=True, evaluator=parallel_stress)
        timing["v5_s"] = time.time() - t2
        last = steps[-1]
        final_line = np.asarray(last.get("new_line_m", last["line_m"]))
        # V6
        comparison = reference_comparison(result.ratio, POLICY["cases"][index], POLICY)
        low, high = POLICY["cases"][index]["acceptance_range"]
        assessment = assess_srm(case["id"], dict(Fs=None, tolerance_profile="strict",
                                                 initial_strength_factor=INITIAL[index]), POLICY)
        ref_levels = refined.get(case["id"], [])
        refined_ratio = ref_levels[-1]["ratio"] if ref_levels else None
        row = dict(id=case["id"], elastic_ratio=result.ratio, elastic_line_m=line,
                   in_5pct_band=bool(low <= result.ratio <= high), allowable_range=[low, high], **comparison,
                   refined_elastic_ratio=refined_ratio,
                   refined_in_5pct_band=None if refined_ratio is None else bool(low <= refined_ratio <= high),
                   rpfem_distance_elastic_m=rpfem_distance(index, line),
                   v4=dict(factors=factors, accepted=[d["factor"] for d in diag if d["accepted"]],
                           first_trial_max_force_rel=max(r["relative_error"] for r in diag[0]["force"]),
                           first_trial_sliding_nodes=diag[0]["sliding_nodes"], path=diag),
                   v5=dict(factor=factor, onset=onset, status=status, steps=len(steps),
                           sliding=[s["sliding_nodes"] for s in steps],
                           max_force_rel=[max(r["relative_error"] for r in s["force"]) for s in steps],
                           new_ratios=[s.get("new_ratio") for s in steps], final_line_m=final_line,
                           rpfem_distance_final_m=rpfem_distance(index, final_line), history=steps),
                   v6=dict(status=assessment["status"], Fs=assessment["Fs"], reasons=assessment["reasons"]),
                   timing=timing)
        out["rows"] = [r for r in out["rows"] if r["id"] != case["id"]] + [row]
        out["stress"] = cache.report()
        write_json(f"b5-v5-v6{tag}.json", out)
        print(f"{case['id']}: elastic R={result.ratio:.5f} band={row['in_5pct_band']} | V4 accepted "
              f"{len(row['v4']['accepted'])}/{len(diag)} first force={row['v4']['first_trial_max_force_rel']:.3e} | "
              f"V5 F={factor:.4f} {status} steps={len(steps)} sliding={row['v5']['sliding']} "
              f"force={['%.2e' % f for f in row['v5']['max_force_rel']]} ratios={row['v5']['new_ratios']} | "
              f"V6 {assessment['status']} | t={ {k: round(v, 1) for k, v in timing.items()} }", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", default="0,1,2,3")
    parser.add_argument("--spacing", type=float, default=.5)
    parser.add_argument("--end-spacing", type=float, default=None)
    parser.add_argument("--iterations", type=int, default=3)
    parser.add_argument("--factor-of-ratio", type=float, default=None,
                        help="V5 at F = k * elastic R instead of the legacy max(initial F, 1.05*onset)")
    args = parser.parse_args()
    tag = "" if args.factor_of_ratio is None else f"-k{args.factor_of_ratio:g}"
    with threadpool_limits(limits=4):
        run([int(c) for c in args.cases.split(",")], args.spacing, args.end_spacing, args.iterations,
            args.factor_of_ratio, tag)
