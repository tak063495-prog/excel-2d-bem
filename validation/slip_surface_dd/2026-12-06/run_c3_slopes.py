"""Whole-surface limit of Case1-4 on fixed cuts by displacement-controlled path following
(default --method follow2: OpeningInterface.follow2 pseudo-arc-length, tension cut-off; --debond adds
debond events; --method follow: the earlier mean-slip displacement control), plus the V6 gate (unchanged).

Cuts: --line refined (default: last level of 2026-12-05b/b1-slope-refine-composite.json),
      b5 (reach-6 elastic line of b5-v5-v6.json) or a JSON file with {"Case1": [[x,y],...], ...}.
Contact panels: --spacing / --end-spacing (as cut_model). Force residual reported per step.
Output c3-slopes{tag}.json, one row per case (resumable).
"""
import argparse
import json
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_c import B, HERE, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from elasticbem.srm_acceptance import assess_srm, reference_comparison
from run_c2_verify_opening import CONDITIONS, MATERIAL, record, summary
from run_v1 import MANIFEST, POLICY

INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]


def lines(source):
    if source == "refined":
        d = json.loads((B / "b1-slope-refine-composite.json").read_text())
        return {c: d[c][-1]["line_m"] for c in ("Case1", "Case2", "Case3", "Case4") if c in d}
    if source == "b5":
        return {r["id"]: r["elastic_line_m"] for r in json.loads((B / "b5-v5-v6.json").read_text())["rows"]}
    return json.loads(open(source).read())


def evaluate(index, line, spacing, end_spacing, max_steps=800, method="follow2", debond=False, gc=None, mu=(), crack=False):
    case = MANIFEST["cases"][index]
    law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
    t0 = time.time()
    closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(line, float), MATERIAL, spacing,
                                       end_spacing=end_spacing))
    build = time.time() - t0
    op = OpeningInterface(closed)
    t1 = time.time()
    if method == "follow2":
        steps, status = op.follow2(law, control="arclength", debond=debond, max_steps=max_steps, gc=gc, cz=gc is not None,
                                   mu_path=mu, crack_on_cycle=crack)
    else:
        steps, status = op.follow(law, mode="displacement", debond=True, max_steps=max_steps)
    path_s = time.time() - t1
    recs = [record(closed, s) for s in steps]
    for r, s in zip(recs, steps):
        r["debonded_nodes"] = s["debonded_nodes"]
    s = summary(recs, status)
    F = s["F_limit"]
    s.update(espfem=case["espfem"], fem=case["fem"],
             rel_espfem=None if F is None else F / case["espfem"] - 1, rel_fem=None if F is None else F / case["fem"] - 1,
             debonded_at_end=int(op.debonded.sum()), events=len(op.events),
             max_force_rel_at_limit=recs[int(np.argmax([r["F"] for r in recs]))]["max_force_rel"] if recs else None)
    low, high = POLICY["cases"][index]["acceptance_range"]
    s["in_5pct_band"] = None if F is None else bool(low <= F <= high)
    s["allowable_range"] = [low, high]
    s["reference"] = reference_comparison(F, POLICY["cases"][index], POLICY) if F is not None else None
    s["F_kind"] = "whole-surface limit (path plateau/peak)" if s["status"] in ("PLATEAU", "PEAK") and s.get("mechanism") \
        else "DIAGNOSTIC only (path stopped before a plateau/peak with a mechanism)"
    fails = {}
    for f in op.failures:
        fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
    return dict(id=case["id"], method=method, debond=debond, cohesive_zone_gc_m=gc, smoothing_mu_path=list(mu), crack_on_cycle=crack, failure_counts=fails, line_m=line, spacing_m=spacing, end_spacing_m=end_spacing, summary=s,
                events=op.events, steps=recs, timing=dict(contact_build_s=build, path_s=path_s))


def v6(index, row, tolerance):
    s = row["summary"]
    ok = s["status"] in ("PLATEAU", "PEAK") and s["mechanism"]
    hist = all(r["contact"]["converged"] and r["max_force_rel"] <= tolerance for r in row["steps"])
    a = assess_srm(MANIFEST["cases"][index]["id"], dict(
        Fs=s["F_limit"] if ok else None, tolerance_profile="strict", history_connected=hist,
        initial_strength_factor=INITIAL[index], limit_confirmed=bool(ok), classification="confirmed_limit" if ok else None,
        limit_method="path following (pseudo-arc-length / mean-slip control), semi-smooth Newton" if ok else None), POLICY)
    return dict(force_tolerance=tolerance, history_within_tolerance=hist, status=a["status"], Fs=a["Fs"],
                candidate_Fs=a["candidate_Fs"], reasons=a["reasons"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cases", default="0,1,2,3")
    p.add_argument("--line", default="refined")
    p.add_argument("--spacing", type=float, default=.5)
    p.add_argument("--end-spacing", type=float, default=.0625, help="< 0: no end grading")
    p.add_argument("--tag", default="")
    p.add_argument("--method", default="follow2", choices=["follow2", "follow"])
    p.add_argument("--debond", action="store_true")
    p.add_argument("--crack", action="store_true", help="follow2 crack_on_cycle (tension cut-off crack front)")
    p.add_argument("--gc", type=float, default=None, help="cohesive-zone opening length (m); enables the cz form")
    p.add_argument("--mu", default="", help="smoothing continuation, e.g. 1e-6,1e-8 (final solve always mu = 0)")
    a = p.parse_args()
    src = lines(a.line)
    path = HERE / f"c3-slopes{a.tag}.json"
    out = json.loads(path.read_text()) if path.exists() else dict(line_source=a.line, rows=[])
    for i in [int(c) for c in a.cases.split(",")]:
        cid = MANIFEST["cases"][i]["id"]
        if cid not in src:
            continue
        row = evaluate(i, src[cid], a.spacing, None if a.end_spacing < 0 else a.end_spacing, method=a.method, debond=a.debond, gc=a.gc,
                       mu=tuple(float(v) for v in a.mu.split(",") if v), crack=a.crack)
        row["v6_strict_1e-7"] = v6(i, row, 1e-7)
        row["v6_relaxed_1e-5"] = v6(i, row, 1e-5)
        out["rows"] = [r for r in out["rows"] if r["id"] != cid] + [row]
        write_json(path.name, out)
        s = row["summary"]
        print(f"{cid}: {s['status']} F={s['F_limit']} eSPFEM={s['espfem']} rel={s['rel_espfem']} band={s['in_5pct_band']} "
              f"slide/open/n={s.get('sliding')}/{s.get('open')}/{s.get('nodes')} debonded={s['debonded_at_end']} "
              f"force@limit={s['max_force_rel_at_limit']} t_build={row['timing']['contact_build_s']:.0f}s "
              f"t_path={row['timing']['path_s']:.0f}s V6(1e-7)={row['v6_strict_1e-7']['status']} "
              f"V6(1e-5)={row['v6_relaxed_1e-5']['status']}", flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
