"""Chord-refinement table for the Dense reference runs (T-5 session 7). Writes e-chord-table.md / .json.
F_mech = F at the first step with every node sliding or open (diagnostic definition, the whole-surface limit is not decided)."""
import json, os, sys, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "d"))
from d_common_post import mech  # noqa: E402
REF = {"Case1": (0.68, 0.69), "Case2": (1.30, 1.36), "Case3": (1.18, 1.20), "Case4": (2.27, 2.28)}
PREV_X = {"Case1": 0.682724, "Case2": 1.315509, "Case3": 1.183223, "Case4": 2.273624}  # session 6, chords .25/.125/.0625
SPENCER = {"Case1": 0.67974, "Case2": 1.31154, "Case3": 1.17549, "Case4": 2.26567}


def dist(F, L, U):
    return max((L - F) / L, (F - U) / U, 0.)


CTL = sys.argv[1] if len(sys.argv) > 1 else "mean"
OUT = sys.argv[2] if len(sys.argv) > 2 else CTL  # 2026-12-06: "arclength-fixB arclength" writes the fix-B runs to e-chord-table-arclength.*
rows = []
for case in ("Case1", "Case2", "Case3", "Case4"):
    for p in sorted(glob.glob(os.path.join(HERE, case, f"ch*-{CTL}", "d2.json")), key=lambda q: -float(q.split("/ch")[-1].split("-")[0])):
        d = json.load(open(p)); ch = float(p.split("/ch")[-1].split("-")[0]); m = mech(d)
        meta = json.load(open(os.path.join(os.path.dirname(p), "meta.json"))) if os.path.exists(os.path.join(os.path.dirname(p), "meta.json")) else {}
        st = d["steps"]; k = m["step"] if m else None
        rows.append(dict(case=case, chord_m=ch, nodes=st[0]["nodes"], unknowns=meta.get("mesh", {}).get("unknowns"), status=d["summary"]["status"],
                         mechanism=m is not None, F_mech=m and m["F_mech"], m_mech_mm=m and m["m_mech_mm"], slope_dF_dm_per_m=m and m["dF_dm_per_m"],
                         slope_over_chord=(m["dF_dm_per_m"] / ch) if m and m["dF_dm_per_m"] is not None else None,
                         force_rel_mech=m and m["force_rel_mech"], force_rel_regions_mech=st[k].get("force_rel_regions") if m else None,
                         min_force_rel_after_mech=m and m["min_force_rel_after_mech"], F_max=max(r["F"] for r in st), steps=len(st),
                         build_s=d["timing"]["contact_build_s"], path_s=d["timing"]["path_s"], peak_rss_MB=d.get("peak_rss_MB")))
out = dict(rows=rows, cases={})
lines = [f"# 弦長の細分化（Dense 基準、mc_cap、選んだ円弧、制御 {CTL}）", "",
         "F_mech は全節点がすべり（または開口）になった最初のステップの F です。" + (
             "面全体の限界の定義と確定値は e-limit-final.md（弦 0.125／0.0625 m から外挿）を見てください。この表は全弦長の一覧（診断）で、Case1 0.03125 m は参考です。"
             "弧長制御の出だしの修正（修正 B）後のコードの値で、修正 B 前の表は e-chord-table-arclength-preB.md に残しています。" if CTL == "arclength-fixB" else "面全体の限界の定義はまだ決まっていません（診断値）。"), "",
         "| ケース | 弦長 m | 節点 | 未知数 | F_mech | 機構後の傾き dF/dm (1/m) | 傾き/弦長 | 合力誤差（機構時） | 上側/下側/全体 | 構築 s | 経路 s | 最大メモリ MB | 状態 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
f = lambda v, fmt: "—" if v is None else format(v, fmt)
for r in rows:
    fr = r["force_rel_regions_mech"] or {}
    lines.append(f"| {r['case']} | {r['chord_m']:g} | {r['nodes']} | {f(r['unknowns'], 'd')} | {f(r['F_mech'], '.6f')} | {f(r['slope_dF_dm_per_m'], '.4f')} | "
                 f"{f(r['slope_over_chord'], '.3f')} | {f(r['force_rel_mech'], '.2e')} | {f(fr.get('upper'), '.1e')}/{f(fr.get('lower'), '.1e')}/{f(fr.get('whole_model'), '.1e')} | "
                 f"{r['build_s']:.0f} | {r['path_s']:.0f} | {f(r['peak_rss_MB'], '.0f')} | {r['status'][:40]} |")
lines += ["", "## 弦長 0 への外挿と収束", "",
          "| ケース | 使った弦長 | 隣り合う 2 点の線形外挿（細かい側から） | a+bh+ch² 最小二乗 | 前回の外挿値との差 | eSPFEM | FEM | Spencer | 5% 判定の距離 |",
          "|---|---|---|---|---|---|---|---|---|"]
for case in REF:
    rr = [r for r in rows if r["case"] == case and r["mechanism"]]
    if len(rr) < 2:
        continue
    h = np.array([r["chord_m"] for r in rr]); F = np.array([r["F_mech"] for r in rr])
    o = np.argsort(h); h, F = h[o], F[o]
    rich = [2 * F[i] - F[i + 1] for i in range(len(h) - 1) if abs(h[i + 1] / h[i] - 2) < 1e-9]
    quad = float(np.polyfit(h, F, 2)[-1]) if len(h) >= 3 else None
    best = rich[0] if rich else None
    L, U = REF[case]
    out["cases"][case] = dict(chords=h.tolist(), F=F.tolist(), richardson_pairs_fine_first=rich, quadratic_fit_F0=quad,
                              diff_vs_prev_extrapolation=None if best is None else best / PREV_X[case] - 1,
                              rel_espfem=None if best is None else best / L - 1, rel_fem=None if best is None else best / U - 1,
                              rel_spencer=None if best is None else best / SPENCER[case] - 1,
                              distance_finest=dist(F[0], L, U), distance_extrapolated=None if best is None else dist(best, L, U))
    c = out["cases"][case]
    lines.append(f"| {case} | {', '.join(f'{v:g}' for v in h)} | {', '.join(f'{v:.6f}' for v in rich)} | {f(quad, '.6f')} | "
                 f"{f(c['diff_vs_prev_extrapolation'] and 100 * c['diff_vs_prev_extrapolation'], '+.3f')}% | {f(c['rel_espfem'] and 100 * c['rel_espfem'], '+.2f')}% | "
                 f"{f(c['rel_fem'] and 100 * c['rel_fem'], '+.2f')}% | {f(c['rel_spencer'] and 100 * c['rel_spencer'], '+.2f')}% | "
                 f"最細 {c['distance_finest']:.4f}／外挿 {f(c['distance_extrapolated'], '.4f')} |")
open(os.path.join(HERE, f"e-chord-table-{OUT}.md"), "w").write("\n".join(lines) + "\n")
json.dump(out, open(os.path.join(HERE, f"e-chord-table-{OUT}.json"), "w"), indent=1)
print("\n".join(lines))
