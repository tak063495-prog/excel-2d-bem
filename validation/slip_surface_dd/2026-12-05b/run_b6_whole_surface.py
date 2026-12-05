"""Item 5 (evaluated quantity): WHOLE-surface strength limit on the fixed V5 cut.

V5 in run_b5_v5v6.py runs at a single strength-reduction factor F (first-local-slip level),
which is a load level for redistribution, not a safety factor. This script makes the
whole-surface limit the evaluated quantity instead:

  F_ws = sup{ F : the Coulomb contact problem with c/F, tan(phi)/F on the fixed cut has a
              converged solution reached by continuation from the bonded/lower-F state }.

Continuation factors F_k = R * MULTS (R = elastic stress ratio of the same cut) are followed with
the previous slip as start; at the first non-converged trial the bracket [last converged, first
failed] is bisected (BISECT times, each from the last converged slip). Each trial records the
contact convergence flag, the PR16-style acceptance (contact converged AND max force residual
<= 1e-7, unchanged), sliding nodes and peak slip. F_ws is a candidate only: V6 (assess_srm,
unchanged) receives it with history_connected = all trials up to F_ws accepted.

Cut, panels and grading are those of b5-v5-v6.json (contact_spacing_m, contact_end_spacing_m).
Output: b6-whole-surface.json (resumable per case), log to stdout.
Usage: python -u run_b6_whole_surface.py --cases 0,1,2,3
"""
import argparse
import json
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import HERE, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.srm import force_balance
from elasticbem.srm_acceptance import assess_srm, reference_comparison
from run_v1 import MANIFEST, POLICY

MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]
INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]
MULTS = (0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0)
BISECT = 5


def trial(problem, law, factor, previous):
    t0 = time.time()
    result = problem.solve(law.reduced(factor), previous_jump=previous)
    force = max(r["relative_error"] for r in force_balance(problem, result))
    conv = bool(result.report["converged"])
    rec = dict(factor=float(factor), contact_converged=conv, accepted=bool(conv and force <= 1e-7),
               max_force_rel=float(force), sliding_nodes=int(np.count_nonzero(result.sliding)),
               nodes=int(len(result.sliding)), peak_abs_jump_m=float(np.max(abs(result.jump))),
               message=str(result.report.get("message", "")), seconds=time.time() - t0)
    return rec, result


def run_case(index, b5, out, label, variant=None):
    case = MANIFEST["cases"][index]
    row = next(r for r in b5["rows"] if r["id"] == case["id"])
    if variant:  # item 2: alternative cut from b2-case3-ranges.json (elastic ratio of that cut)
        alt = next(r for r in json.loads((HERE / "b2-case3-ranges.json").read_text())["rows"]
                   if r["id"] == case["id"] and r["variant"]["label"] == variant)
        row = dict(row, elastic_ratio=alt["ratio"], elastic_line_m=alt["line_m"])
    c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
    law = Coulomb(c, tanphi)
    R = row["elastic_ratio"]
    problem = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(row["elastic_line_m"]),
                                        MATERIAL, b5["contact_spacing_m"], end_spacing=b5["contact_end_spacing_m"]))
    trials, prev, last_ok, first_bad = [], None, None, None
    t0 = time.time()
    for m in MULTS:
        rec, res = trial(problem, law, R * m, prev)
        trials.append(rec)
        print(f"{case['id']} F={rec['factor']:.5f} conv={rec['contact_converged']} acc={rec['accepted']} "
              f"slide={rec['sliding_nodes']}/{rec['nodes']} jump={rec['peak_abs_jump_m']:.3e} "
              f"force={rec['max_force_rel']:.2e} t={rec['seconds']:.0f}s", flush=True)
        if not rec["contact_converged"]:
            first_bad = rec["factor"]
            break
        last_ok, prev = rec["factor"], res.jump.copy()
    if last_ok is not None and first_bad is not None:
        for _ in range(BISECT):
            mid = .5 * (last_ok + first_bad)
            rec, res = trial(problem, law, mid, prev)
            rec["bisection"] = True
            trials.append(rec)
            print(f"{case['id']} bisect F={mid:.5f} conv={rec['contact_converged']} acc={rec['accepted']} "
                  f"slide={rec['sliding_nodes']}/{rec['nodes']} jump={rec['peak_abs_jump_m']:.3e} "
                  f"force={rec['max_force_rel']:.2e} t={rec['seconds']:.0f}s", flush=True)
            if rec["contact_converged"]:
                last_ok, prev = mid, res.jump.copy()
            else:
                first_bad = mid
    ok = [t for t in trials if t["contact_converged"] and t["factor"] <= (last_ok or 0)]
    connected = bool(ok) and all(t["accepted"] for t in ok)
    bracket = [last_ok, first_bad]
    width = None if None in bracket else first_bad - last_ok
    low, high = POLICY["cases"][index]["acceptance_range"]
    assessment = assess_srm(case["id"], dict(Fs=last_ok if first_bad is not None else None,
                                             tolerance_profile="strict", history_connected=connected,
                                             initial_strength_factor=INITIAL[index],
                                             search_resolution=width), POLICY)
    rec = dict(id=case["id"], cut_source=variant or "b5-v5-v6.json elastic_line_m", elastic_ratio=R, whole_surface_limit_F=last_ok if first_bad is not None else None,
               bracket=bracket, bracket_width=width, limit_bracketed=first_bad is not None and last_ok is not None,
               limit_over_elastic_ratio=None if last_ok is None else last_ok / R,
               in_5pct_band_candidate=None if last_ok is None or first_bad is None else bool(low <= last_ok <= high),
               allowable_range=[low, high], reference=reference_comparison(last_ok, POLICY["cases"][index], POLICY),
               history_all_accepted_force_1e_7=connected, trials=trials, seconds=time.time() - t0,
               v6=dict(status=assessment["status"], Fs=assessment["Fs"], candidate_Fs=assessment["candidate_Fs"],
                       reasons=assessment["reasons"]))
    out["rows"] = [r for r in out["rows"] if r["id"] != case["id"]] + [rec]
    write_json(f"b6-whole-surface{label}.json", out)
    print(f"{case['id']} RESULT F_ws={rec['whole_surface_limit_F']} bracket={bracket} R={R:.5f} "
          f"band={rec['in_5pct_band_candidate']} connected={connected} V6={assessment['status']} "
          f"t={rec['seconds']:.0f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cases", default="0,1,2,3")
    p.add_argument("--label", default="", help="suffix for parallel per-case outputs (use --label=-x)")
    p.add_argument("--b2-variant", default=None, help="use the cut of this b2-case3-ranges.json variant label")
    a = p.parse_args()
    b5 = json.loads((HERE / "b5-v5-v6.json").read_text())
    path = HERE / f"b6-whole-surface{a.label}.json"
    out = json.loads(path.read_text()) if path.exists() else dict(rows=[], multipliers=MULTS, bisections=BISECT,
                                                                   contact_spacing_m=b5["contact_spacing_m"],
                                                                   contact_end_spacing_m=b5["contact_end_spacing_m"])
    with threadpool_limits(limits=2):
        for i in [int(c) for c in a.cases.split(",")]:
            run_case(i, b5, out, a.label, a.b2_variant)
