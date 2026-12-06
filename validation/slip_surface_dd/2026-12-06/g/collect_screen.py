"""T-9: collect chord-0.25 screening results (g-*-ch0.25-h0.5-*.json in screen-box/ and screen-pc/) into
g-screen-table.json / .md, rank per case by F at mechanism formation (F_mech), add rpfem-upper-mechanism distance.
Refinement selection rule (same for every case): top 3 by F_mech + best deep (min y < 2 m) + best non-deep + best c1 below-toe circle
+ best c2 base-following composite (each only if it reached mechanism), if not already in.
screen-x3000/ (re-runs with MAX_STEPS 3000 of STEP_CAP runs whose last F was below the prune threshold) override earlier files."""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "..", "2026-12-05b")]
import numpy as np  # noqa: E402
from common_d import write_json  # noqa: E402
from run_b1_search import rpfem_distance  # noqa: E402

CASES = ("Case1", "Case2", "Case3", "Case4")
rows, seen = [], set()
files = sorted(glob.glob(os.path.join(HERE, "screen-x3000", "g-*-ch0.25-h0.5-*.json")))
files += sorted(f for f in glob.glob(os.path.join(HERE, "screen-*", "g-*-ch0.25-h0.5-*.json")) if "screen-x3000" not in f)
for f in files:
    d = json.load(open(f))
    if (d["gid"], d["case"]) in seen:  # same job run on both machines (bit-identical code); keep the first
        continue
    seen.add((d["gid"], d["case"]))
    m = d.get("mech")
    rows.append(dict(gid=d["gid"], id=d["id"], source=d["source"], kind=d["kind"], case=d["case"], min_y_m=d["min_y_m"],
                     entry_x=d["line_m"][0][0], exit_x=d["line_m"][-1][0], status=d["status"],
                     F_mech=None if m is None else m["F_mech"], F_max=d["summary"].get("F_max"),
                     force_rel_mech=None if m is None else m["force_rel_mech"],
                     rpfem_dist_m=rpfem_distance(CASES.index(d["case"]), np.asarray(d["line_m"])),
                     file=os.path.relpath(f, HERE)))
out, sel = {}, {}
for c in CASES:
    r = sorted([x for x in rows if x["case"] == c and x["F_mech"] is not None], key=lambda x: x["F_mech"])
    out[c] = dict(n_total=sum(x["case"] == c for x in rows), n_mech=len(r), ranked=r,
                  no_mech=[x for x in rows if x["case"] == c and x["F_mech"] is None])
    pick = [x["gid"] for x in r[:3]]
    for cond in (lambda x: x["min_y_m"] < 2, lambda x: x["min_y_m"] >= 2, lambda x: x["source"] == "c1-below-toe", lambda x: x["kind"] == "composite"):
        b = next((x for x in r if cond(x)), None)
        if b and b["gid"] not in pick:
            pick.append(b["gid"])
    sel[c] = pick
write_json(os.path.join(HERE, "g-screen-table.json"), dict(rule=__doc__, cases=out, refine_selection=sel))
L = ["# T-9 screening (chord 0.25 m, spacing 0.5 m, arc-length, mc_cap, elastic gravity, F at mechanism)", ""]
for c in CASES:
    o = out[c]
    L += [f"## {c}: {o['n_mech']}/{o['n_total']} reached mechanism", "", "| rank | gid | id | source | min y m | exit x | F_mech | rpfem dist m | status |", "|---|---|---|---|---|---|---|---|---|"]
    for k, x in enumerate(o["ranked"][:12]):
        L.append(f"| {k+1} | {x['gid']} | {x['id']} | {x['source']} | {x['min_y_m']:.2f} | {x['exit_x']:.1f} | {x['F_mech']:.4f} | {x['rpfem_dist_m']:.2f} | {x['status'][:30]} |")
    for nm, cond in (("best deep (min y<2)", lambda x: x["min_y_m"] < 2), ("best c2 composite", lambda x: x["kind"] == "composite"), ("best c1 below-toe", lambda x: x["source"] == "c1-below-toe")):
        b = next((x for x in o["ranked"] if cond(x)), None)
        if b:
            L.append(f"\n{nm}: {b['gid']} {b['id']} min y {b['min_y_m']:.2f} F_mech {b['F_mech']:.4f} (rank {o['ranked'].index(b)+1})")
    L += ["", f"refine: {sel[c]}", ""]
open(os.path.join(HERE, "g-screen-table.md"), "w").write("\n".join(L))
print("\n".join(L))
