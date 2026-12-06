"""arcstart: compare fix-B circle runs (box-runs/<Case>/ch<h>-arclength-fixB) with the stored dense_reference arc-length runs
(unfixed code): F at the mechanism, Fmax, number of steps, status, and whether the step-by-step F history is identical."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REF = sys.argv[1] if len(sys.argv) > 1 else "/workspace/excel-2d-bem-dd-v2-20261205/validation/slip_surface_dd/2026-12-06/dense_reference"
rows = []
def info(p):
    d = json.load(open(p)); st = d["steps"]
    k = next((i for i, s in enumerate(st) if s["sliding_nodes"] + s["open_nodes"] == s["nodes"]), None)
    return d, st, k
for c in ("Case1", "Case2", "Case3", "Case4"):
    for h in ("0.25", "0.125", "0.0625"):
        d0, s0, k0 = info(f"{REF}/{c}/ch{h}-arclength/d2.json")
        d1, s1, k1 = info(f"{HERE}/box-runs/{c}/ch{h}-arclength-fixB/d2.json")
        same = len(s0) == len(s1) and all(a["F"] == b["F"] for a, b in zip(s0, s1))
        rows.append(dict(case=c, chord=h, F_mech_ref=s0[k0]["F"], F_mech_B=s1[k1]["F"], Fmax_ref=max(s["F"] for s in s0),
                         Fmax_B=max(s["F"] for s in s1), steps=(len(s0), len(s1)), history_identical=same,
                         caps=len(d1.get("arcstart", {}).get("ds_caps", [])), status_B=d1["summary"]["status"][:40]))
for r in rows:
    print(f"{r['case']} {r['chord']:>6}  F_mech ref {r['F_mech_ref']:.10f}  B {r['F_mech_B']:.10f}  Fmax ref {r['Fmax_ref']:.10f}  B {r['Fmax_B']:.10f}"
          f"  steps {r['steps']}  identical={r['history_identical']}  caps={r['caps']}")
json.dump(rows, open(os.path.join(HERE, "cmp_circle_B.json"), "w"), indent=1)
