"""T-9 final table: for each case the refined candidates (refine/g-GID-ch{0.25,0.125,0.0625}-h0.25-CASE.json, fix-B code,
spacing 0.25 m, arc-length, mc_cap, elastic gravity, no K0) -> F at mechanism -> limit = 2F(0.0625) - F(0.125);
selected surface = minimum limit (same rule for all cases). Compares with eSPFEM/FEM/rpfem/GeO_FEM/LEM, V5/V6 by the 5% band
criterion, rpfem upper-mechanism distance, Jia 2024 Fig.4 main band (digitized panels a=Case1, c=Case3 only).
Writes g-limit.md/.json and figs/g-selected-surfaces.png, figs/g-extrapolation.png."""
import glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "..", "2026-12-05b")]
import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from common_d import write_json  # noqa: E402
from run_b1_search import rpfem_distance, rpfem_top  # noqa: E402

CASES = ("Case1", "Case2", "Case3", "Case4")
ESP = dict(Case1=.68, Case2=1.30, Case3=1.18, Case4=2.27)
FEM = dict(Case1=.69, Case2=1.36, Case3=1.20, Case4=2.28)
LEM = dict(Case1=.65, Case2=1.30, Case3=1.06, Case4=2.24)
GEO = dict(Case1=.6825, Case2=1.3375, Case3=1.1875, Case4=2.1469)
RPF = dict(Case1=(.6700, .6799), Case2=(1.3017, 1.3111), Case3=(1.1553, 1.1741), Case4=(2.2503, 2.2648))
OLD = dict(Case1=.6827, Case2=1.3153, Case3=1.1831, Case4=2.2732)  # dense_reference/e-limit-final.md (fix B); Case3 = K0 method A (old)
# Jia 2024 Fig.4 main band (digitized y-intervals of the plastic colour, f/case3-evidence/jia2024_fig4_digitize.txt)
JIA = dict(Case1={10: (4.62, 6.88), 12: (3.79, 5.38), 14: (3.38, 4.55), 16: (3.57, 3.79)},
           Case3={10: (3.80, 6.27), 12: (3.16, 5.09), 14: (3.04, 4.46), 16: (3.16, 3.61)})
CH = (0.25, 0.125, 0.0625)


def y_at(line, x):
    line = np.asarray(line)
    return float(np.interp(x, line[:, 0], line[:, 1])) if line[0, 0] <= x <= line[-1, 0] else None


res = {}
for c in CASES:
    gids = sorted({os.path.basename(f).split("-")[1] for f in glob.glob(os.path.join(HERE, "refine", f"g-*-h0.25-{c}.json"))})
    rows = []
    for g in gids:
        pts, d0 = [], None
        for h in CH:
            f = os.path.join(HERE, "refine", f"g-{g}-ch{h:g}-h0.25-{c}.json")
            if not os.path.exists(f):
                pts.append(None); continue
            d = json.load(open(f)); d0 = d0 or d
            m = d["mech"]
            pts.append(None if m is None else dict(chord_m=h, F_mech=m["F_mech"], force_rel_mech=m["force_rel_mech"], nodes=m["nodes"],
                                                   status=d["status"], opening_sha256=d.get("opening_sha256")))
        ok = pts[1] is not None and pts[2] is not None  # definition uses 0.125 and 0.0625 only; 0.25 is reference
        lim = 2 * pts[2]["F_mech"] - pts[1]["F_mech"] if ok else None
        line = d0["line_m"]
        rows.append(dict(gid=g, id=d0["id"], source=d0["source"], kind=d0["kind"], min_y_m=d0["min_y_m"],
                         entry_x=line[0][0], exit_x=line[-1][0], points=pts, limit=lim,
                         rpfem_dist_m=rpfem_distance(CASES.index(c), np.asarray(line)), line_m=line,
                         jia_y={x: y_at(line, x) for x in (10, 12, 14, 16)}))
    done = sorted([r for r in rows if r["limit"] is not None], key=lambda r: r["limit"])
    sel = done[0] if done else None
    deep = next((r for r in done if r["min_y_m"] < 2), None)
    shallow = next((r for r in done if r["min_y_m"] >= 2), None)
    o = dict(rows=rows, ranked=[r["gid"] for r in done], selected=sel and sel["gid"], best_deep=deep and deep["gid"], best_shallow=shallow and shallow["gid"])
    if sel:
        L, U = ESP[c], FEM[c]; F = sel["limit"]
        o.update(limit=F, rel=dict(espfem=F / L - 1, fem=F / U - 1, lem=F / LEM[c] - 1, geofem=F / GEO[c] - 1,
                                   rpfem_lower=F / RPF[c][0] - 1, rpfem_upper=F / RPF[c][1] - 1, old_table=F / OLD[c] - 1),
                 distance=max((L - F) / L, (F - U) / U, 0.), V5_V6="合格" if max((L - F) / L, (F - U) / U, 0.) <= .05 else "不合格")
    res[c] = o
write_json(os.path.join(HERE, "g-limit.json"), dict(rule=__doc__, cases=res))

T = ["# T-9 4 ケース共通の面選び（K0 なし、弾性自重の初期状態、修正 B コード）", "",
     "候補：f/f-candidates-all.json（181 面、全ケース共通）。弦 0.25 m・要素 0.5 m で機構時 F により絞り込み（g-screen-table.md）、"
     "各ケースの上位 3 面＋最良の深い面（最深 y<2 m）＋最良の浅い面を要素 0.25 m・弦 0.25／0.125／0.0625 m で解き、限界 F = 2F(0.0625) − F(0.125)。最小の限界 F の面を選ぶ。", "",
     "| ケース | 選ばれた面 | 最深 y m | 入口 x→出口 x | 限界 F | 参考 4 桁 | eSPFEM | FEM | rpfem 下〜上 | GeO_FEM | LEM | 対 eSPFEM | 対 FEM | 対 GeO_FEM | 対 LEM | V5/V6 | rpfem 機構との距離 m |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for c in CASES:
    o = res[c]
    if not o.get("selected"):
        T.append(f"| {c} | （未完） |" + " |" * 15); continue
    s = next(r for r in o["rows"] if r["gid"] == o["selected"]); F = o["limit"]; R = o["rel"]
    T.append(f"| {c} | {s['gid']} {s['id']} | {s['min_y_m']:.2f} | {s['entry_x']:.1f}→{s['exit_x']:.1f} | **{F:.2f}** | {F:.4f} | {ESP[c]:.2f} | {FEM[c]:.2f} | {RPF[c][0]:.4f}〜{RPF[c][1]:.4f} | {GEO[c]:.4f} | {LEM[c]:.2f} | "
             f"{100*R['espfem']:+.1f}% | {100*R['fem']:+.1f}% | {100*R['geofem']:+.1f}% | {100*R['lem']:+.1f}% | {o['V5_V6']}（距離 {o['distance']:.3f}） | {s['rpfem_dist_m']:.2f} |")
T += ["", "## 各ケースの精査候補（限界 F の小さい順）", ""]
for c in CASES:
    o = res[c]
    T += [f"### {c}", "", "| gid | id | 最深 y m | 出口 x | F(0.25) | F(0.125) | F(0.0625) | 限界 F | rpfem 距離 m | y(x=12/14/16) |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(o["rows"], key=lambda r: (r["limit"] is None, r["limit"] or 0)):
        fp = [("—" if p is None else f"{p['F_mech']:.4f}") for p in r["points"]]
        lim_s = "未完" if r["limit"] is None else f"{r['limit']:.4f}"
        jy = "/".join("—" if r["jia_y"][x] is None else f"{r['jia_y'][x]:.2f}" for x in (12, 14, 16))
        T.append(f"| {r['gid']} | {r['id']} | {r['min_y_m']:.2f} | {r['exit_x']:.1f} | {fp[0]} | {fp[1]} | {fp[2]} | {lim_s} | {r['rpfem_dist_m']:.2f} | {jy} |")
    if c in JIA:
        T.append(f"\nJia Fig.4 主帯（読み取り）y 区間：" + "、".join(f"x={x}: {a:.2f}〜{b:.2f}" for x, (a, b) in JIA[c].items()))
    T.append("")
open(os.path.join(HERE, "g-limit.md"), "w").write("\n".join(T))
print("\n".join(T))

fig, axs = plt.subplots(2, 2, figsize=(14, 8))
for ax, c in zip(axs.flat, CASES):
    o = res[c]
    pts, w = rpfem_top(CASES.index(c))
    ax.scatter(pts[:, 0], pts[:, 1], s=4, c="0.6", label="rpfem upper mechanism (top 10% jumps)")
    for x, (a, b) in JIA.get(c, {}).items():
        ax.plot([x, x], [a, b], color="orange", lw=5, alpha=.6, label="Jia Fig.4 main band" if x == 10 else None)
    for r in o["rows"]:
        if r["limit"] is None:
            continue
        L = np.asarray(r["line_m"]); is_sel = r["gid"] == o["selected"]
        ax.plot(L[:, 0], L[:, 1], lw=2.5 if is_sel else .9, color="red" if is_sel else ("tab:blue" if r["min_y_m"] < 2 else "tab:green"),
                label=f"{r['gid']} {r['limit']:.4f}" + (" (selected)" if is_sel else ""))
    ax.plot([0, 10, 16, 20], [10, 10, 4, 4], "k", lw=1.5); ax.plot([0, 20], [0, 0], "k", lw=1)
    ax.set_aspect("equal"); ax.set_xlim(0, 20); ax.set_ylim(-.3, 10.5); ax.set_title(f"{c}: limit F of refined candidates")
    ax.legend(fontsize=6, loc="lower left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "..", "figs", "g-selected-surfaces.png"), dpi=130)
fig, axs = plt.subplots(1, 4, figsize=(16, 4))
for ax, c in zip(axs, CASES):
    for r in res[c]["rows"]:
        if r["limit"] is None:
            continue
        xs = [0] + [h for h, p in zip(CH, r["points"]) if p is not None]
        ys = [r["limit"]] + [p["F_mech"] for p in r["points"] if p is not None]
        ax.plot(xs, ys, "o-", ms=3, label=f"{r['gid']} {r['limit']:.4f}", lw=2 if r["gid"] == res[c]["selected"] else .8)
    ax.axhspan(ESP[c], FEM[c], color="0.9"); ax.set_title(c + " (grey: [eSPFEM, FEM])"); ax.set_xlabel("chord m"); ax.legend(fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "..", "figs", "g-extrapolation.png"), dpi=130)
