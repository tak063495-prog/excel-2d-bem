"""Diagnostic (small): normal / shear response at the cut-end nodes (crest entry and exit) for one slope case.
Checks the sign of diag(Pg) (opening must relieve compression) and of the 1x1 / 2x2 principal minors of the
normal complementarity matrix -Pg (P-matrix property: unique solution of the opening LCP).
Usage: diag_c5a_end_nodes.py CASE_INDEX OUT.json"""
import json
import math
import sys

import numpy as np

from common_c import write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_c3_slopes import lines
from run_v1 import MANIFEST

k, OUT = int(sys.argv[1]), sys.argv[2]
cid = MANIFEST["cases"][k]["id"]
line = np.asarray(lines("refined")[cid], float)
op = OpeningInterface(ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625)))
n = op.n
M = -op.Pg  # d(compression)/d(gap); P-matrix wanted for the opening LCP
d = np.diag(M)
bad1 = np.flatnonzero(d <= 0).tolist()
bad2 = []
for i in range(n - 1):
    sub = M[i:i + 2, i:i + 2]
    if np.linalg.det(sub) <= 0:
        bad2.append(i)
# eigenvalues of the symmetric part (positive definite => P-matrix)
ev = np.linalg.eigvalsh(.5 * (M + M.T))
ends = list(range(4)) + list(range(n - 4, n))
pos = np.asarray(op.c.points if hasattr(op.c, "points") else [[np.nan, np.nan]] * n)
res = dict(case=cid, n=n, diag_M_min=float(d.min()), diag_M_argmin=int(np.argmin(d)), nonpositive_diag=bad1,
           nonpositive_2x2_minor_at=bad2, sym_part_eig_min=float(ev.min()), sym_part_eig_max=float(ev.max()),
           ends=[dict(node=i, diag_M=float(d[i]), diag_St=float(op.c.shear_response[i, i]),
                      p0_kPa=float(op.p0[i]), s0_kPa=float(op.s0[i])) for i in ends],
           diag_M_quantiles=np.quantile(d, [0, .05, .5, .95, 1]).tolist())
extra = [int(v) for v in sys.argv[3:]]
res["local_blocks"] = []
for i in extra:
    # local 2x2 response of node i: [d shear, d compression] / [d slip, d gap]
    blk = [[float(op.c.shear_response[i, i]), float(op.Sg[i, i])], [float(op.c.pressure_response[i, i]), float(op.Pg[i, i])]]
    res["local_blocks"].append(dict(node=i, block=blk, p0_kPa=float(op.p0[i]), s0_kPa=float(op.s0[i])))
    print("node", i, "block [[dS/dj, dS/dg],[dP/dj, dP/dg]] =", np.round(blk, 1).tolist())
write_json(OUT, res)
print(json.dumps({kk: res[kk] for kk in ("case", "n", "diag_M_min", "diag_M_argmin", "nonpositive_diag",
                                          "nonpositive_2x2_minor_at", "sym_part_eig_min", "diag_M_quantiles")}))
for e in res["ends"]:
    print(e)
