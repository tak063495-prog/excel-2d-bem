"""T-9 (2026-12-06 10:5x JST, user approval 10:43): one candidate set shared by Case1-4 (no K0, no case-specific treatment).
Union of
 (a) f-candidates-a.json grid circles (entry x E_X, exit x X_X, sweeps DTH, deep arcs with lowest point 0.1 / 1.0 m);
 (b) f-candidates-b.json DP-window circle fits (found per case with the same windows/floors; every distinct circle is evaluated for ALL cases);
 (c1) below-toe circles: lowest point below the toe level (y = 3.5 / 3.0 / 2.5 m) and exit beyond the toe (x = 17 / 18 / 19 m), entry x in E_X;
 (d) appended after the first 177 (gids unchanged): the circle fits of the b1 refined DP lines of d/d1-fit-lines.json
     (source b1-refined, the previous selection for Case1/2/4 and the old Case3 floor line), evaluated for ALL cases;
 (c2) base-following composite surfaces: entry arc tangent to the line y = yb (0.1 / 0.5 m), a flat run along y = yb, exit arc tangent to it;
      entry arc / exit arc are circles through the entry / exit point with horizontal tangent at (xa, yb) / (xb, yb),
      xa = Ex + k (Ey - yb), xb = X - k' (Xy - yb) with k = k' in {1.0, 1.25}; entry x in {1, 2, 4}, exit x in {18, 19.5}.
Each geometry is stored by its parameters so the polyline can be regenerated for any chord (0.25 / 0.125 / 0.0625 m).
Writes f-candidates-all.json."""
import json, math, os, sys
from common_f import *  # noqa  (E_X, curve, valid, ground_y, circle_for_low, write_json, np, HERE)
import common_d

def circle_line(E, X, dth_deg, chord):
    common_d.CHORD = chord
    return common_d.curve(np.asarray(E, float), np.asarray(X, float), math.radians(dth_deg), 0.)[0]

def arc_pts(c, r, a0, a1, chord):
    n = max(4, int(math.ceil(abs(a1 - a0) * r / chord)))
    t = np.linspace(a0, a1, n + 1)
    return np.c_[c[0] + r * np.cos(t), c[1] + r * np.sin(t)]

def composite_line(E, X, yb, xa, xb, chord):
    E, X = np.asarray(E, float), np.asarray(X, float)
    r1 = ((E[0] - xa) ** 2 + (E[1] - yb) ** 2) / (2 * (E[1] - yb)); c1 = np.array([xa, yb + r1])
    r2 = ((X[0] - xb) ** 2 + (X[1] - yb) ** 2) / (2 * (X[1] - yb)); c2 = np.array([xb, yb + r2])
    a_e = math.atan2(E[1] - c1[1], E[0] - c1[0])
    a_e = a_e - 2 * math.pi if a_e > 0 else a_e  # go counter-clockwise (down and right) to the bottom point
    p1 = arc_pts(c1, r1, a_e, -math.pi / 2, chord)
    nf = max(1, int(math.ceil((xb - xa) / chord))); flat = np.c_[np.linspace(xa, xb, nf + 1), np.full(nf + 1, yb)]
    a_x = math.atan2(X[1] - c2[1], X[0] - c2[0]); p2 = arc_pts(c2, r2, -math.pi / 2, a_x, chord)
    pts = np.vstack([p1, flat[1:], p2[1:]]); pts[0], pts[-1] = E, X
    return pts

def line_of(g, chord):
    if g["kind"] == "circle":
        return circle_line(g["entry"], g["exit"], g["dtheta_deg"], chord)
    return composite_line(g["entry"], g["exit"], g["yb"], g["xa"], g["xb"], chord)

def ok(pts):
    if not valid(pts):
        return False
    return True

if __name__ == "__main__":
    geos, seen = [], set()
    def add(g, src):
        key = (g["kind"],) + tuple(np.round(np.r_[g["entry"], g["exit"], [g.get("dtheta_deg", 0), g.get("yb", 0), g.get("xa", 0), g.get("xb", 0)]], 4))
        if key in seen:
            return
        pts = line_of(g, 0.25)
        if not ok(pts):
            return
        seen.add(key)
        g.update(source=src, min_y_m=float(pts[:, 1].min()), exit_x_m=float(g["exit"][0]), entry_x_m=float(g["entry"][0]))
        geos.append(g)
    a = json.load(open(os.path.join(HERE, "f-candidates-a.json")))
    for r in a["rows"]:
        add(dict(id="a:" + r["id"], kind="circle", entry=list(r["entry"]), exit=list(r["exit"]), dtheta_deg=r["dtheta_deg"]), "a-" + r["source"])
    b = json.load(open(os.path.join(HERE, "f-candidates-b.json")))
    for r in b["rows"]:
        c = r["circle"]
        if c is None:
            continue
        L = np.asarray(c["line_m"])
        add(dict(id="b:" + r["id"], kind="circle", entry=list(L[0]), exit=list(L[-1]), dtheta_deg=c["dtheta_deg"]), "b-dp-window")
    for ex in E_X:
        for xx in (17.0, 18.0, 19.0):
            E, X = np.array([ex, ground_y(ex)]), np.array([xx, ground_y(xx)])
            for yl in (3.5, 3.0, 2.5):
                c = circle_for_low(E, X, yl)
                if c is not None:
                    add(dict(id=f"c1:E{ex:g}-X{xx:g}-y{yl:g}", kind="circle", entry=list(E), exit=list(X), dtheta_deg=c["dtheta_deg"]), "c1-below-toe")
    for ex in (1.0, 2.0, 4.0):
        for xx in (18.0, 19.5):
            for yb in (0.1, 0.5):
                for k in (1.0, 1.25):
                    E, X = np.array([ex, ground_y(ex)]), np.array([xx, ground_y(xx)])
                    xa, xb = ex + k * (E[1] - yb), xx - k * (X[1] - yb)
                    if xa < xb - 0.25:
                        add(dict(id=f"c2:E{ex:g}-X{xx:g}-yb{yb:g}-k{k:g}", kind="composite", entry=list(E), exit=list(X), yb=yb, xa=xa, xb=xb), "c2-base-composite")
    d1 = json.load(open(os.path.join(HERE, "..", "d", "d1-fit-lines.json")))
    for r in d1["rows"]:
        if r["source"] == "b1-refined":
            c = r["fits"]["circle"]; L = np.asarray(c["line_m"])
            add(dict(id=f"d:b1-refined-{r['case']}", kind="circle", entry=list(L[0]), exit=list(L[-1]), dtheta_deg=c["dtheta_deg"]), "d-b1-refined")
    for i, g in enumerate(geos):
        g["gid"] = f"G{i:03d}"
    write_json(os.path.join(HERE, "f-candidates-all.json"), dict(rule=__doc__, geometries=geos))
    import collections
    print(len(geos), collections.Counter(g["source"] for g in geos))
