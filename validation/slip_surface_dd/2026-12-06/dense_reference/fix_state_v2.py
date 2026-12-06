"""Re-derive the node state column with the v2 rule (open: gap > 1e-12 m) for runs dumped with the v1 rule (gap > 0).
The v1 files are kept as nodes_*.v1-state.csv. usage: python3 fix_state_v2.py RUN_DIR"""
import csv, json, os, sys
import numpy as np
d = sys.argv[1]
m = json.load(open(os.path.join(d, "meta.json")))
z = np.load(os.path.join(d, "steps_nodes.npz"))
ks = {"nodes_mechanism.csv": m["mechanism_step"], "nodes_final.csv": len(z["F"]) - 1}
for name in ("nodes_mechanism.csv", "nodes_final.csv"):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        continue
    v1 = p.replace(".csv", ".v1-state.csv")
    if os.path.exists(v1):
        raise SystemExit(f"{v1} exists")
    os.rename(p, v1)
    rows = list(csv.reader(open(v1)))
    h = rows[0]; io, ig = h.index("state"), h.index("opening_m")
    sl = z["sliding"][ks[name]]
    for q, r in enumerate(rows[1:]):
        r[io] = "open" if float(r[ig]) > 1e-12 else ("slide" if sl[q] else "stick")
    csv.writer(open(p, "w", newline="")).writerows(rows)
m["state_rule"] = "open: stored gap > 1e-12 m; slide: |slip increment| > 1e-8 in the step; stick otherwise (re-derived by fix_state_v2.py)"
json.dump(m, open(os.path.join(d, "meta.json"), "w"), indent=1, ensure_ascii=False)
