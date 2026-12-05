"""Diagnostic: where the slope path (follow2 arc-length, tension cut-off, crack_on_cycle) stops for one case.
Usage: diag_c4c_slope.py CASE_INDEX OUT.json"""
import collections
import math
import sys

import numpy as np

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_c3_slopes import lines
from run_v1 import MANIFEST

k, OUT = int(sys.argv[1]), sys.argv[2]
case = MANIFEST["cases"][k]
line = lines("refined")[case["id"]]
closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(line, float), MATERIAL, .5, end_spacing=.0625))
op = OpeningInterface(closed)
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
recs = []
op.trace = []
E_ = __import__("os").environ
steps, status = op.follow2(law, control="arclength", crack_on_cycle=True, first_load=bool(E_.get("FIRST_LOAD")), branch_guard=bool(E_.get("GUARD")), ds_max=float(E_.get("DS_MAX", "0")) or None, restart_after_crack=bool(E_.get("RESTART")), release_steps=int(E_.get("RELEASE", "0")), open_mouth=bool(E_.get("MOUTH")), pivot_fallback=bool(E_.get("PIVOT")), callback=recs.append, max_steps=int(sys.argv[3]) if len(sys.argv) > 3 else 200)
tr = op.trace[-300:]
sw = collections.Counter()
for a, b in zip(tr, tr[1:]):
    for i in set(a[0]) ^ set(b[0]):
        sw[("slide", i)] += 1
    for i in set(a[1]) ^ set(b[1]):
        sw[("open", i)] += 1
r = recs[-1]["result"] if recs else None
ratio = (np.abs(r.shear) / np.maximum(r.capacity, 1e-12)) if r else None
res = dict(case=case["id"], status=status, n=op.n, first_slip_F=1 / op.first_slip_lambda(law), failures=op.failures[:40],
           events=op.events, path=[dict(F=q["F"], m=q["mean_slip_m"], slide=q["sliding_nodes"], open=q["open_nodes"],
                                        its=q["newton_iterations"], ds=q["step_control"], psi=q["psi"]) for q in recs],
           switches=[dict(kind=a, node=int(b), count=c) for (a, b), c in sw.most_common(30)],
           last_ratio=None if r is None else ratio.tolist(), last_compression=None if r is None else r.compression.tolist())
write_json(OUT, res)
print(case["id"], status, "n", op.n, "F_first", res["first_slip_F"], "steps", len(recs))
for q in res["path"][-5:]:
    print(q)
print("failures", [(f["after_step"], "%.1e" % f["ds"], f["reason"][:50]) for f in op.failures[:12]])
print("events", op.events)
print("switches", sw.most_common(12))
if r is not None:
    print("stick", np.flatnonzero(ratio < .999).tolist()[:60])
    print("min p", float(r.compression.min()), "argmin", int(np.argmin(r.compression)))
