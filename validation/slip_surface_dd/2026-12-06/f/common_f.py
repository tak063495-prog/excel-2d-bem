"""T-9 (2026-12-06): one candidate rule for Case1-4 (no case-specific treatment, no K0).
(a) circles on a grid of entry x, exit x and sweep angle, plus deep arcs with the lowest point at y = 0.1 / 1.0 m, geometry shared by all cases;
(b) circles fitted (entry/exit fixed, least squares) to the best DP stress-ratio lines found in fixed entry windows
    and depth floors (b1 global settings: grid 0.5 m, reach 6, composite sampling 0.5 m), per case.
Final surface = minimum DD F at mechanism (arc-length, tension=mc_cap)."""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "d"), os.path.join(HERE, "..")]
import numpy as np  # noqa: E402
import common_d  # noqa: E402
from common_d import GROUND, curve, valid, ground_y, write_json  # noqa: E402

E_X = (1.0, 2.0, 4.0, 6.0, 8.0, 9.5)
X_X = (13.0, 16.0, 18.0, 19.5)
DTH = (30.0, 50.0, 70.0, 90.0, 110.0, 130.0)  # sweep angles (deg)
Y_LOW = (0.1, 1.0)  # plus arcs whose lowest point is at these depths (deep, near the floor)
WINDOWS = ((2.0, 5.0), (5.0, 8.0), (8.0, 10.0))
FLOORS = (0.0, 2.0, 3.0)


def lowest(E, X, dth):
    pts, *_ = curve(E, X, dth, 0., n=400)
    return float(pts[:, 1].min()), pts


def circle_for_low(E, X, ylow):
    """sweep angle giving the lowest point ylow (bisection; lowest y decreases with the sweep). None if invalid."""
    lo, hi = 1e-3, math.pi * 0.999
    ya, _ = lowest(E, X, lo)
    yb, _ = lowest(E, X, hi)
    if not (yb <= ylow <= ya):
        return None
    for _ in range(80):
        m = .5 * (lo + hi)
        if lowest(E, X, m)[0] > ylow:
            lo = m
        else:
            hi = m
    dth = .5 * (lo + hi)
    pts, c, r0, a0 = curve(E, X, dth, 0.)
    if not valid(pts):
        return None
    return dict(dtheta_deg=math.degrees(dth), centre_m=c, radius_m=r0, line_m=pts, min_y_m=float(pts[:, 1].min()))


def circle_for_sweep(E, X, dth_deg):
    pts, c, r0, a0 = curve(E, X, math.radians(dth_deg), 0.)
    if not valid(pts):
        return None
    return dict(dtheta_deg=dth_deg, centre_m=c, radius_m=r0, line_m=pts, min_y_m=float(pts[:, 1].min()))
