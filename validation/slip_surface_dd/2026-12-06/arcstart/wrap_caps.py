"""Run a script with OpeningInterface.follow2 wrapped: after every follow2 call print the arc-length ratio statistics
(max ds/|secant|_W) and the number of ds caps of the arcstart fix. Usage: python wrap_caps.py SCRIPT ARGS..."""
import os, runpy, sys
from elasticbem.slip_surface_dd.opening import OpeningInterface
_f = OpeningInterface.follow2
def follow2(self, *a, **k):
    out = _f(self, *a, **k)
    r = getattr(self, "arc_ratios", [])
    print(f"ARCSTART follow2 status={out[1]} arc_steps={len(r)} max_ratio={max(r) if r else None} "
          f"caps={len(getattr(self, 'ds_caps', []))} first_caps={getattr(self, 'ds_caps', [])[:3]}", flush=True)
    return out
OpeningInterface.follow2 = follow2
script = os.path.abspath(sys.argv[1]); sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(script))
runpy.run_path(script, run_name="__main__")
