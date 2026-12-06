"""GRAVITY_WORKERS check: parallel boundary_rhs equals the serial loop bit for bit (Case4 circle chord 0.25 cut model)."""
import json, os, sys, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import numpy as np
from elasticbem.model import build
from elasticbem.gravity import boundary_rhs
from elasticbem.slip_surface_dd.geometry import cut_model
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST
import copy
d1 = json.load(open(os.path.join(HERE, "d1-fit-lines.json")))
row = next(r for r in d1["rows"] if r["case"] == "Case4" and r["source"] == "b1-refined")
m = cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(row["fits"]["circle"]["line_m"]), MATERIAL, .25, end_spacing=.0625)
regions = build(copy.deepcopy(m))[0]
out = {}
for wk in ("1", "8"):
    os.environ["GRAVITY_WORKERS"] = wk
    t = time.time(); r = [boundary_rhs(g["mesh"], g["mat"]) for g in regions]; out[wk] = (r, time.time() - t)
    print("workers", wk, "time %.1f s" % out[wk][1], flush=True)
same = all(np.array_equal(a[0], b[0]) for a, b in zip(out["1"][0], out["8"][0]))
info = [(a[1]["evaluations"], b[1]["evaluations"], a[1]["max_last_change_m"], b[1]["max_last_change_m"]) for a, b in zip(out["1"][0], out["8"][0])]
print("bitwise_equal", same, info)
