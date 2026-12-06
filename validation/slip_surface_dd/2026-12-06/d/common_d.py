"""D (2026-12-06, T-5 user decision): replace the searched slope lines by a circular arc or a logarithmic spiral
r = r0 exp(theta tan(phi)) through the same entry and exit, then follow the DD path on it.

Family through fixed entry E and exit X (counter-clockwise sweep dtheta from E to X about the centre c, i.e. the
sliding mass rotates counter-clockwise for this right-facing slope; r grows toward the exit so that the rigid
rotation velocity makes the angle phi with the spiral, the kinematic (dilatant) condition of the upper bound):
    X - c = k R(dtheta) (E - c),  k = exp(dtheta tan(phi_s))   ->  c = (I - k R)^-1 (X - k R E)
phi_s = 0 gives the circle. One free parameter dtheta; fitted by least squares of the distances of the original
line points to the curve, subject to: x increasing, inside the slope (below the ground, y >= Y_MIN)."""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C_DIR = HERE.parent
GROUND = np.array([[0., 10.], [10., 10.], [16., 4.], [20., 4.]])
Y_MIN = 0.0625
CHORD = 0.25


def rot(a):
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


def centre(E, X, dth, tphi):
    k = math.exp(dth * tphi)
    R = k * rot(dth)
    return np.linalg.solve(np.eye(2) - R, X - R @ E)


def curve(E, X, dth, tphi, n=None):
    E, X = np.asarray(E, float), np.asarray(X, float)
    c = centre(E, X, dth, tphi)
    v = E - c
    r0, a0 = float(np.hypot(*v)), math.atan2(v[1], v[0])
    if n is None:
        # arc length of the spiral: r0 * (k - 1)/tphi * sqrt(1+tphi^2), or r0*dth for the circle
        s = r0 * dth if tphi == 0 else r0 * (math.exp(dth * tphi) - 1) / tphi * math.sqrt(1 + tphi ** 2)
        n = max(8, int(math.ceil(s / CHORD)))
    t = np.linspace(0., dth, n + 1)
    r = r0 * np.exp(t * tphi)
    pts = c + np.c_[r * np.cos(a0 + t), r * np.sin(a0 + t)]
    pts[0], pts[-1] = E, X
    return pts, c, r0, a0


def ground_y(x):
    return np.interp(x, GROUND[:, 0], GROUND[:, 1])


def valid(pts):
    x, y = pts[:, 0], pts[:, 1]
    if np.any(np.diff(x) <= 0):
        return False
    inner = pts[1:-1]
    return bool(np.all(inner[:, 1] < ground_y(inner[:, 0]) - 1e-6) and np.all(inner[:, 1] >= Y_MIN)
                and np.all((inner[:, 0] > 0) & (inner[:, 0] < 20)))


def point_line_distance(points, line):
    line = np.asarray(line, float)
    d = np.diff(line, axis=0)
    off = np.asarray(points, float)[:, None] - line[:-1]
    f = np.clip(np.einsum("ijk,jk->ij", off, d) / np.sum(d ** 2, axis=1), 0, 1)
    return np.linalg.norm(off - f[..., None] * d, axis=2).min(axis=1)


def fit(line, tphi):
    """least-squares dtheta; returns dict with the curve and deviations (orig points -> curve, and back)."""
    line = np.asarray(line, float)
    E, X = line[0], line[-1]
    best = None
    grid = np.linspace(0.02, math.pi * 0.995, 800)
    def obj(dth):
        pts, *_ = curve(E, X, dth, tphi, n=400)
        if not valid(pts):
            return None
        return float(np.mean(point_line_distance(line, pts) ** 2))
    vals = [(obj(d), d) for d in grid]
    ok = [(v, d) for v, d in vals if v is not None]
    if not ok:
        return None
    v0, d0 = min(ok)
    h = grid[1] - grid[0]
    lo, hi = d0 - h, d0 + h
    for _ in range(60):  # golden section inside the bracket, invalid points treated as +inf
        m1, m2 = lo + .382 * (hi - lo), lo + .618 * (hi - lo)
        f1, f2 = obj(m1), obj(m2)
        f1 = np.inf if f1 is None else f1
        f2 = np.inf if f2 is None else f2
        if f1 < f2:
            hi = m2
        else:
            lo = m1
    dth = .5 * (lo + hi)
    if obj(dth) is None or obj(dth) > v0:
        dth = d0
    pts, c, r0, a0 = curve(E, X, dth, tphi)
    dense, *_ = curve(E, X, dth, tphi, n=2000)
    d_orig = point_line_distance(line, dense)
    d_back = point_line_distance(dense, line)
    return dict(dtheta_rad=dth, dtheta_deg=math.degrees(dth), centre_m=c, r0_m=r0, r_exit_m=float(r0 * math.exp(dth * tphi)),
                spiral_tan_phi=tphi, line_m=pts, vertices=len(pts), min_y_m=float(pts[:, 1].min()),
                dev_orig_to_fit_max_m=float(d_orig.max()), dev_orig_to_fit_mean_m=float(d_orig.mean()),
                dev_fit_to_orig_max_m=float(d_back.max()), dev_fit_to_orig_mean_m=float(d_back.mean()),
                rms_m=float(np.sqrt(np.mean(d_orig ** 2))))


def candidates():
    """b1 refined lines + K0 method A (local reference: local-full, local-shear) lines."""
    b1 = json.loads((C_DIR.parent / "2026-12-05b" / "b1-slope-refine-composite.json").read_text())
    k0 = json.loads((C_DIR / "k0" / "k0-candidate-lines.json").read_text())["candidates"]
    out = []
    for cid in ("Case1", "Case2", "Case3", "Case4"):
        out.append(dict(case=cid, source="b1-refined", line_m=b1[cid][-1]["line_m"]))
        for var in ("local-full", "local-shear"):
            key = f"{var}/{cid}"
            if key in k0:
                out.append(dict(case=cid, source=f"k0-A-{var}", line_m=k0[key]["line_m"]))
    return out


def write_json(path, value):
    def conv(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(value, indent=1, default=conv) + "\n")
