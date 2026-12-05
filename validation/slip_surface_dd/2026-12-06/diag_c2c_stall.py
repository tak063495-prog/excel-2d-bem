"""Diagnostic (stdout only): failure reasons and node states at the planar-cohesion stall (Case4 c, phi)."""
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
case = MANIFEST["cases"][3]
law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
recs = []
steps, st = op.follow(law, debond=True, max_steps=600, callback=recs.append)
print(st, recs[-1]["F"], "steps", len(recs), "events", op.events)
print(collections.Counter(f["reason"][:40] for f in op.failures))
print("last failures", op.failures[-5:])
r = recs[-1]["result"]
ratio = np.abs(r.shear) / np.maximum(r.capacity, 1e-12)
print("ratio<0.999 nodes", np.flatnonzero(ratio < .999).tolist())
print("p of those", np.round(r.compression[ratio < .999], 2).tolist())
print("shear sign", np.sign(r.shear).astype(int).tolist())
