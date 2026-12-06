"""mean-slip control vs arc-length control on the same chord (Dense reference). Writes e-control-compare.md/.json.
Compares F_mech (first step with every node sliding/open) and F(m) interpolated at common mean slips."""
import json, os, sys, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "d"))
from d_common_post import mech  # noqa: E402
rows = []
for case in ("Case1", "Case2", "Case3", "Case4"):
    for pa in sorted(glob.glob(os.path.join(HERE, case, "ch*-arclength", "d2.json"))):
        pm = pa.replace("-arclength", "-mean")
        if not os.path.exists(pm):
            continue
        ch = float(pa.split("/ch")[-1].split("-")[0])
        A, M = json.load(open(pa)), json.load(open(pm)); ma, mm = mech(A), mech(M)
        if ma is None or mm is None:
            rows.append(dict(case=case, chord_m=ch, mech_arclength=ma is not None, mech_mean=mm is not None)); continue
        fa = np.array([[r["mean_slip_m"], r["F"]] for r in A["steps"]]); fm = np.array([[r["mean_slip_m"], r["F"]] for r in M["steps"]])
        # monotone part of each curve (loading branch, mean slip increasing)
        def mono(a):
            keep = [0]
            for i in range(1, len(a)):
                if a[i, 0] > a[keep[-1], 0]:
                    keep.append(i)
            return a[keep]
        fa, fm = mono(fa), mono(fm)
        lo, hi = max(fa[0, 0], fm[0, 0], 1e-4), min(fa[-1, 0], fm[-1, 0])
        # arc-length points (sparse) against the densely stepped mean-control curve interpolated at the same m
        sel = (fa[:, 0] >= lo) & (fa[:, 0] <= hi)
        d = fa[sel, 1] / np.interp(fa[sel, 0], fm[:, 0], fm[:, 1]) - 1 if sel.any() else np.array([np.nan])
        at = {}
        for mmm in (5e-3, 10e-3, mm["m_mech_mm"] * 1e-3, 15e-3):
            if lo <= mmm <= hi:
                at[f"{mmm * 1e3:.3f}mm"] = dict(arclength=float(np.interp(mmm, fa[:, 0], fa[:, 1])), mean=float(np.interp(mmm, fm[:, 0], fm[:, 1])))
        rows.append(dict(case=case, chord_m=ch, F_mech_arclength=ma["F_mech"], F_mech_mean=mm["F_mech"], rel_F_mech=ma["F_mech"] / mm["F_mech"] - 1,
                         m_mech_mm_arclength=ma["m_mech_mm"], m_mech_mm_mean=mm["m_mech_mm"], steps_arclength=len(A["steps"]), steps_mean=len(M["steps"]),
                         slope_arclength=ma["dF_dm_per_m"], slope_mean=mm["dF_dm_per_m"], force_rel_arclength=ma["force_rel_mech"], force_rel_mean=mm["force_rel_mech"],
                         common_m_range_mm=[lo * 1e3, hi * 1e3], max_abs_rel_F_on_common_m=float(np.nanmax(abs(d))), F_at_m=at))
lines = ["# mean-slip 制御と弧長制御の比較（同じ弦長、Dense 基準、mc_cap）", "",
         "F(m) の差は、弧長制御の各ステップ点（平均すべり m ≥ 0.1 mm の共通範囲）での F と、細かく刻んだ mean 制御の曲線を同じ m で線形補間した F との比です。F_mech は全節点がすべり（開口）になった最初のステップの F で、ステップの刻みに左右されます。", "",
         "| ケース | 弦長 m | F_mech 弧長 | F_mech mean | 差 | 機構時の m (mm) 弧長/mean | 共通範囲の F(m) の最大差 | 共通範囲 m (mm) | 傾き 弧長/mean | ステップ数 弧長/mean |",
         "|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    if "F_mech_mean" not in r:
        lines.append(f"| {r['case']} | {r['chord_m']:g} | 機構 {'あり' if r['mech_arclength'] else 'なし'} | 機構 {'あり' if r['mech_mean'] else 'なし'} | — | — | — | — | — | — |"); continue
    lines.append(f"| {r['case']} | {r['chord_m']:g} | {r['F_mech_arclength']:.6f} | {r['F_mech_mean']:.6f} | {100 * r['rel_F_mech']:+.3f}% | "
                 f"{r['m_mech_mm_arclength']:.2f}/{r['m_mech_mm_mean']:.2f} | {100 * r['max_abs_rel_F_on_common_m']:.3f}% | "
                 f"{r['common_m_range_mm'][0]:.2f}–{r['common_m_range_mm'][1]:.2f} | {r['slope_arclength']:.4f}/{r['slope_mean']:.4f} | {r['steps_arclength']}/{r['steps_mean']} |")
open(os.path.join(HERE, "e-control-compare.md"), "w").write("\n".join(lines) + "\n")
json.dump(rows, open(os.path.join(HERE, "e-control-compare.json"), "w"), indent=1)
print("\n".join(lines))
