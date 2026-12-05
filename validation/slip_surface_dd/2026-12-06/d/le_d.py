"""Rigid-body limit analyses on a slip line for the right-facing slope (mass moves toward increasing x, downward).
Slices are vertical columns between the line and the ground; weight per column gamma * area, applied at the column
centroid. Strength reduction F: c/F, tan(phi)/F.
  spencer(line)    : Spencer's method (force AND moment equilibrium of every slice, parallel interslice forces at a
                     common inclination theta); valid for any line shape. Base normal force may become tensile (no
                     tension cut-off), as in the FEM reference.
  bishop(line, c)  : Bishop's simplified method (moment about the circle centre, interslice shear neglected);
                     reference only (it is a simplified method).
  moment_circle    : overall moment equilibrium of the rigid body about the circle centre with the base normal
                     stress taken from Spencer's solution (so not the simplified assumption) -> equals Spencer's F
                     by construction; reported as a check of the moment balance.
  ub_spiral(E, X)  : kinematic upper bound of a rigid rotation on a log-spiral with the reduced friction angle
                     phi_F (tan phi_F = tan phi / F, associated flow), through the fixed entry E and exit X;
                     F solved as the consistent root (scan + Brent), and minimised over the sweep angle."""
import math

import numpy as np
from scipy.optimize import brentq, fsolve, minimize_scalar

from common_d import GROUND, centre, curve, ground_y, valid

GAMMA = 20.


def columns(line, n=600):
    line = np.asarray(line, float)
    xe = np.linspace(line[0, 0], line[-1, 0], n + 1)
    yb = np.interp(xe, line[:, 0], line[:, 1])
    yg = ground_y(xe)
    xm = .5 * (xe[1:] + xe[:-1])
    b = np.diff(xe)
    h0, h1 = yg[:-1] - yb[:-1], yg[1:] - yb[1:]
    area = .5 * (h0 + h1) * b
    ybm = .5 * (yb[1:] + yb[:-1])
    ygm = .5 * (yg[1:] + yg[:-1])
    W = GAMMA * area
    cy = .5 * (ybm + ygm)
    dx, dy = b, np.diff(yb)
    l = np.hypot(dx, dy)
    t = np.c_[dx, dy] / l[:, None]          # motion direction of the mass along the base (toward the exit)
    nrm = np.c_[-t[:, 1], t[:, 0]]           # base normal pointing into the mass (upward)
    base = np.c_[xm, ybm]
    return dict(W=W, cx=xm, cy=cy, l=l, t=t, n=nrm, base=base)


def _march(col, c, tp, F, th):
    d = np.array([math.cos(th), math.sin(th)])
    Z = 0.
    N = np.zeros(len(col["W"]))
    for i in range(len(N)):
        A = np.column_stack([col["n"][i] - tp / F * col["t"][i], -d])
        rhs = np.array([0., GAMMA * 0 + col["W"][i]]) + (c * col["l"][i] / F) * col["t"][i] - Z * d
        N[i], Z = np.linalg.solve(A, rhs)
    return N, Z


def _moment(col, c, tp, F, N, about=(0., 0.)):
    S = (c * col["l"] + N * tp) / F
    o = np.asarray(about)
    rw = np.c_[col["cx"], col["cy"]] - o
    rb = col["base"] - o
    fw = np.c_[np.zeros_like(col["W"]), -col["W"]]
    fb = N[:, None] * col["n"] - S[:, None] * col["t"]
    cross = lambda r, f: r[:, 0] * f[:, 1] - r[:, 1] * f[:, 0]
    return float(np.sum(cross(rw, fw)) + np.sum(cross(rb, fb)))


def spencer(line, c, tp, F0=1., th0=-.2):
    col = columns(line)
    scale = float(np.sum(col["W"]))
    def eqs(v):
        F, th = v
        N, Z = _march(col, c, tp, F, th)
        return [Z / scale, _moment(col, c, tp, F, N, about=col["base"].mean(axis=0)) / (scale * 10)]
    best = None
    for th in (th0, 0., -.4, .2, -.6, .4, -.8, .6, .8):
        for F in (F0, .5 * F0, 2 * F0, 1.2, .7, 2.3):
            sol, info, ier, _ = fsolve(eqs, [F, th], full_output=True)
            if ier == 1 and sol[0] > 0 and max(abs(np.array(eqs(sol)))) < 1e-10:
                best = sol
                break
        if best is not None:
            break
    if best is None:
        return None
    F, th = best
    N, Z = _march(col, c, tp, F, th)
    return dict(F=float(F), theta_deg=float(math.degrees(th)), min_normal_stress_kPa=float(np.min(N / col["l"])),
                tensile_base_fraction=float(np.mean(N < 0)), weight_kN=float(np.sum(col["W"])), N=N, col=col)


def bishop(line, cen, c, tp):
    col = columns(line)
    cen = np.asarray(cen, float)
    def g(F):
        # vertical equilibrium per slice without interslice shear
        ny, ty = col["n"][:, 1], col["t"][:, 1]
        N = (col["W"] + c * col["l"] / F * ty) / (ny - tp / F * ty)
        return _moment(col, c, tp, F, N, about=cen)
    try:
        F = brentq(g, 0.05, 20.)
    except ValueError:
        return None
    return dict(F=float(F))


def moment_check(sp, cen, c, tp):
    """residual of the overall moment balance about the circle centre with Spencer's base forces (relative)."""
    col, N = sp["col"], sp["N"]
    return _moment(col, c, tp, sp["F"], N, about=cen) / (sp["weight_kN"] * 10)


def ub_value(E, X, dth, c, tp, F):
    tF = tp / F
    pts, cen, r0, a0 = curve(E, X, dth, tF, n=800)
    if not valid(pts):
        return None
    col = columns(pts)
    # external work rate (omega = 1, counter-clockwise): sum W (xc - x)
    wext = float(np.sum(col["W"] * (cen[0] - col["cx"])))
    r = np.linalg.norm(col["base"] - cen, axis=1)
    diss = float(np.sum(c * math.cos(math.atan(tF)) * r * col["l"]))  # c_F * cos(phi_F) * v * l, times F
    return diss / wext if wext > 0 else None


def ub_spiral(E, X, c, tp, dth=None):
    """F = D(c) / W_ext with the spiral of angle phi_F; fixed point in F; dth fixed or minimised."""
    E, X = np.asarray(E, float), np.asarray(X, float)
    def F_of(dthv):
        # consistent root of g(F) = ub_value(F) - F (the spiral angle depends on F): scan, then brentq
        Fs = np.geomspace(.1, 20., 120)
        prev = None
        for F in Fs:
            v = ub_value(E, X, dthv, c, tp, F)
            h = None if v is None else v - F
            if prev is not None and h is not None and prev[1] > 0 >= h:
                g = lambda q: (ub_value(E, X, dthv, c, tp, q) or 1e9) - q
                return float(brentq(g, prev[0], F, xtol=1e-13))
            prev = None if h is None else (F, h)
        return None
    if dth is not None:
        F = F_of(dth)
        return None if F is None else dict(F=F, dtheta_deg=math.degrees(dth))
    grid = np.linspace(.05, math.pi * .99, 300)
    vals = [(F_of(d), d) for d in grid]
    ok = [(v, d) for v, d in vals if v is not None]
    if not ok:
        return None
    v0, d0 = min(ok)
    h = grid[1] - grid[0]
    res = minimize_scalar(lambda d: F_of(d) if F_of(d) is not None else 1e9, bounds=(d0 - h, d0 + h), method="bounded",
                          options=dict(xatol=1e-7))
    if F_of(res.x) is not None and F_of(res.x) < v0:
        return dict(F=float(F_of(res.x)), dtheta_deg=math.degrees(res.x))
    return dict(F=float(v0), dtheta_deg=math.degrees(d0))
