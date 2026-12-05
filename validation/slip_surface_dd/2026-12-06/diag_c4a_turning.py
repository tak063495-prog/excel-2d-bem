"""Diagnostic: node states where the planar Case4 path stops / turns (follow2 arc-length, plain tension
cut-off), and which nodes switch state while Newton cycles. Output diag-c4a-turning.json + stdout."""
import collections
import math
import sys

import numpy as np

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST

OUT = sys.argv[1] if len(sys.argv) > 1 else "diag-c4a-turning.json"
k = int(sys.argv[2]) if len(sys.argv) > 2 else 3
line = np.array([[6., 10.], [16., 4.]])
closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
op = OpeningInterface(closed)
case = MANIFEST["cases"][k]
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
recs = []
op.trace = []
steps, status = op.follow2(law, control="arclength", callback=recs.append, max_steps=400)
r = recs[-1]["result"]
x = closed.length_scale
ratio = np.abs(r.shear) / np.maximum(r.capacity, 1e-12)
s_pos = np.array([0.] + list(np.cumsum(np.linalg.norm(np.diff(np.asarray(closed.boundary.pairs, float)[:, :0], axis=0), axis=1)))) if False else None
last = op.trace[-300:]
switch = collections.Counter()
for a, b in zip(last, last[1:]):
    for i in set(a[0]) ^ set(b[0]):
        switch[("slide", i)] += 1
    for i in set(a[1]) ^ set(b[1]):
        switch[("open", i)] += 1
res = dict(status=status, F_last=recs[-1]["F"], steps=len(recs), failures=op.failures,
           last_state=dict(compression_kPa=r.compression.tolist(), shear_kPa=r.shear.tolist(), capacity_kPa=r.capacity.tolist(),
                           jump_m=r.jump.tolist(), ratio=ratio.tolist()),
           path=[dict(F=q["F"], m=q["mean_slip_m"], slide=q["sliding_nodes"], open=q["open_nodes"], its=q["newton_iterations"],
                      ds=q["step_control"]) for q in recs],
           cycling_switch_counts=[dict(kind=a, node=int(b), count=c) for (a, b), c in switch.most_common(30)],
           trace_tail_residuals=[t[2] for t in last[-50:]])
write_json(OUT, res)
print(status, recs[-1]["F"], len(recs))
print("stick (ratio<0.999):", np.flatnonzero(ratio < .999).tolist())
print("open:", np.flatnonzero(np.asarray(r.capacity) == 0).tolist()[:40])
print("p first 12:", np.round(r.compression[:12], 3).tolist())
print("cycling switches:", switch.most_common(15))
print("residual tail:", ["%.1e" % t[2] for t in last[-12:]])
