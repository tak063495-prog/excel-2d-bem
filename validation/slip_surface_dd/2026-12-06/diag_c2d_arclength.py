"""Diagnostic (stdout): arc-length path with debond events on the planar cut (Case4 and Case1 c, phi)."""
import collections
import math

import numpy as np

from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import MATERIAL, CONDITIONS
from run_v1 import MANIFEST

line = np.array([[6., 10.], [16., 4.]])
cl = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, .5, end_spacing=.0625))
op = OpeningInterface(cl)
for idx in (3, 0):
    case = MANIFEST["cases"][idx]
    law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
    recs = []
    steps, st = op.follow(law, mode="arclength", debond=True, max_steps=800, callback=recs.append)
    Fs = [r["F"] for r in recs]
    print(case["id"], st, "steps", len(recs), "Fmax", max(Fs) if Fs else None, "F_end", Fs[-1] if Fs else None,
          "m_end", recs[-1]["mean_slip_m"] if recs else None, "events", len(op.events),
          "slide/open", (recs[-1]["sliding_nodes"], recs[-1]["open_nodes"]) if recs else None)
    print("  F trail", [round(f, 5) for f in Fs[::max(1, len(Fs) // 15)]])
    print("  m trail", [round(r["mean_slip_m"], 6) for r in recs[::max(1, len(recs) // 15)]])
    print("  failures", collections.Counter(f["reason"][:40] for f in op.failures))
