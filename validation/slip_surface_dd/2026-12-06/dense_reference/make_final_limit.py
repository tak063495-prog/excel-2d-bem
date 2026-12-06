"""Whole-surface limit (user decision 2026-12-06 09:56 JST): F at mechanism formation (first step with every node sliding),
arc-length control, chords 0.25/0.125/0.0625 m, linear extrapolation to chord 0 from the two finest (2F(0.0625)-F(0.125)).
Writes e-limit-final.md/.json and figs_report_20261206/e-limit-extrapolation.png.
2026-12-06 11:1x (user approval 10:59): runs of fix B (opening.follow2 sec_cap_neg_only, folders ch<h>-arclength-fixB) are used;
the pre-fix outputs are kept as e-limit-final-preB.* and e-limit-extrapolation-preB.png. Case1 chord 0.03125 (fix B) is added
as a reference point only; the definition (extrapolation from 0.125 and 0.0625 m) is unchanged."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "d"))
from d_common_post import mech  # noqa: E402
REF = {"Case1": (0.68, 0.69), "Case2": (1.30, 1.36), "Case3": (1.18, 1.20), "Case4": (2.27, 2.28)}
SPENCER = {"Case1": 0.67974, "Case2": 1.31154, "Case3": 1.17549, "Case4": 2.26567}
SURF = {"Case1": "b1 細分化線の円弧", "Case2": "b1 細分化線の円弧", "Case3": "K0 方式 A local-shear 線の円弧", "Case4": "b1 細分化線の円弧"}
CH = (0.25, 0.125, 0.0625)
SUF = os.environ.get("RUN_SUFFIX", "arclength-fixB")
PRE = json.load(open(os.path.join(HERE, "e-limit-final-preB.json")))
out = {}
for c in REF:
    pts = []
    for h in CH:
        d = json.load(open(os.path.join(HERE, c, f"ch{h:g}-{SUF}", "d2.json"))); m = mech(d)
        pts.append(dict(chord_m=h, F_mech=m["F_mech"], force_rel_mech=m["force_rel_mech"], slope=m["dF_dm_per_m"], nodes=m["nodes"]))
    F = [p["F_mech"] for p in pts]
    lim = 2 * F[2] - F[1]
    L, U = REF[c]
    dist = max((L - lim) / L, (lim - U) / U, 0.)
    out[c] = dict(surface=SURF[c], points=pts, limit=lim, limit_2dp=round(lim, 2), coarse_pair_extrapolation=2 * F[1] - F[0],
                  rel_espfem=lim / L - 1, rel_fem=lim / U - 1, rel_spencer=lim / SPENCER[c] - 1, distance=dist,
                  tier="excellent" if dist <= .01 else ("pass" if dist <= .05 else "fail"), V5_V6="合格" if dist <= .05 else "不合格",
                  criterion="extrapolated F within the 5% reference band [eSPFEM, FEM] (user decision 2026-12-06 09:57 JST); force residual is reference only",
                  finest_vs_limit=F[2] / lim - 1, run_suffix=SUF, limit_preB=PRE[c]["limit"], F_0p0625_preB=PRE[c]["points"][2]["F_mech"])
    p3 = os.path.join(HERE, c, f"ch0.03125-{SUF}", "d2.json")
    if os.path.exists(p3):
        m = mech(json.load(open(p3)))
        out[c]["reference_0p03125"] = dict(chord_m=0.03125, F_mech=m["F_mech"], force_rel_mech=m["force_rel_mech"], nodes=m["nodes"],
                                           extrap_0p0625_0p03125=2 * m["F_mech"] - F[2],
                                           predicted_from_definition_line=F[2] - (F[1] - F[2]) / 2)
L1 = ["# 面全体の限界（定義：弧長制御で機構ができた時点の F を弦長 0 に外挿、2026-12-06 09:56 JST 決定）", "",
      "外挿は弦長 0.125 m と 0.0625 m の 2 点からの線形外挿です。条件は tension=mc_cap（テンションカットなし）です。", "",
      "**2026-12-06 11 時台更新（ユーザー承認 10:59 JST）**：弧長制御の出だしの修正（修正 B、`opening.py` `follow2` の `sec_cap_neg_only`）後のコードで解き直した値です（フォルダ `ch<弦長>-arclength-fixB`）。"
      "12 本中 9 本は修正前と全段同一で、弦 0.0625 m の Case2／3／4 だけが変わりました（元の計算でも予測 λ がわずかに負で、ds を 1/4 にして通っていたため、修正後は刻みが変わる）。"
      "修正 B 前の表は `e-limit-final-preB.md` に残しています。", "",
      "Case3 のすべり面は、4 ケース共通の手順で選び直している最中です（T-9）。Case3 の値は変わる可能性があります。", "",
      "判定の基準（ユーザー決定、2026-12-06 09:57 JST）：V5・V6 は、外挿した F が [eSPFEM, FEM] の 5% 判定の範囲に入れば合格です（距離 = max((L−F)/L, (F−U)/U, 0) ≤ 0.05、L = eSPFEM、U = FEM）。合力誤差 1e-7 は合否の条件から外し、参考値として記録します。", "",
      "| ケース | 面 | 限界 F（小数第 2 位） | 参考 4 桁 | 弦 0.0625 m の F | eSPFEM | FEM | Spencer（同じ円弧） | 対 eSPFEM | 対 FEM | 対 Spencer | 距離 | 区分 | V5/V6 | 合力誤差（0.0625 m、参考） |",
      "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for c, r in out.items():
    L1.append(f"| {c} | {r['surface']} | **{r['limit']:.2f}** | {r['limit']:.4f} | {r['points'][2]['F_mech']:.4f} | {REF[c][0]:.2f} | {REF[c][1]:.2f} | {SPENCER[c]:.4f} | "
              f"{100 * r['rel_espfem']:+.2f}% | {100 * r['rel_fem']:+.2f}% | {100 * r['rel_spencer']:+.2f}% | {r['distance']:.3f} | {r['tier']} | {'合格' if r['distance'] <= .05 else '不合格'} | {r['points'][2]['force_rel_mech']:.1e} |")
pair = {c: 100 * abs(r["limit"] / r["coarse_pair_extrapolation"] - 1) for c, r in out.items()}
_fr = [r["points"][2]["force_rel_mech"] for r in out.values()]
L1 += ["", f"- 合力誤差は弦 0.0625 m で {min(_fr) * 1e6:.1f}〜{max(_fr) * 1e6:.1f}e-6 です（弦長にほぼ比例して小さくなります）。許容値 1e-5 と 1e-6 の水準で F が変わる量は 0.1〜0.2% 程度と見積もられ、小数第 2 位には影響しません。"
       "この量は有限の弦長どうしの差で、弦長 0 への外挿でほぼ取り除かれます。外挿値の組による違いは "
       + "／".join(f"{c} {v:.3f}%" for c, v in pair.items()) + " です。",
       f"- Case2 は {out['Case2']['limit']:.4f} で、小数第 2 位の四捨五入の境目（1.315）に近い値です（外挿値の組による違い {pair['Case2']:.3f}%）。弦 0.0625 m の F（{out['Case2']['points'][2]['F_mech']:.4f}）は 1.32 で、eSPFEM 1.30 と FEM 1.36 の間にあります。"]
L1 += ["", "## 修正 B 前との比較", "", "| ケース | 弦 0.0625 m の F（修正 B 前 → 後） | 限界 F 参考 4 桁（前 → 後） | 小数第 2 位（前 → 後） |", "|---|---|---|---|"]
for c, r in out.items():
    L1.append(f"| {c} | {r['F_0p0625_preB']:.6f} → {r['points'][2]['F_mech']:.6f} | {r['limit_preB']:.4f} → {r['limit']:.4f} | {r['limit_preB']:.2f} → {r['limit']:.2f} |")
r3 = out["Case1"].get("reference_0p03125")
if r3:
    L1 += ["", "## 参考：Case1 弦 0.03125 m（修正 B、確定値の定義には使わない）", "",
           f"- 機構時の F {r3['F_mech']:.6f}（{r3['nodes']} 節点、機構時の合力誤差 {r3['force_rel_mech']:.1e}）。0.125／0.0625 m の直線から予想される値 {r3['predicted_from_definition_line']:.6f} との差 "
           f"{100 * (r3['F_mech'] / r3['predicted_from_definition_line'] - 1):+.3f}%。",
           f"- 0.0625／0.03125 m の 2 点から弦長 0 へ延ばすと {r3['extrap_0p0625_0p03125']:.6f}（確定値 {out['Case1']['limit']:.6f} との差 {100 * (r3['extrap_0p0625_0p03125'] / out['Case1']['limit'] - 1):+.3f}%、小数第 2 位は同じ）。",
           "- 弦 0.03125 m の他のケースは計算していません（ユーザー決定：小数第 2 位で足りる）。"]
open(os.path.join(HERE, "e-limit-final.md"), "w").write("\n".join(L1) + "\n")
json.dump(out, open(os.path.join(HERE, "e-limit-final.json"), "w"), indent=1, ensure_ascii=False)
fig, axs = plt.subplots(1, 4, figsize=(16, 4))
for ax, (c, r) in zip(axs, out.items()):
    h = [p["chord_m"] for p in r["points"]]; F = [p["F_mech"] for p in r["points"]]
    ax.plot(h, F, "o-", color="k", label="DD F_mech (arc-length, fix B)")
    ax.plot([0, .0625], [r["limit"], F[2]], "k--", lw=1)
    ax.plot([0], [r["limit"]], "r*", ms=12, label=f"limit {r['limit']:.4f}")
    if "reference_0p03125" in r:
        ax.plot([0.03125], [r["reference_0p03125"]["F_mech"]], "o", mfc="none", color="tab:red", label="ref. chord 0.03125 (fix B)")
    ax.axhline(REF[c][0], color="tab:blue", ls=":", label=f"eSPFEM {REF[c][0]:.2f}")
    ax.axhline(REF[c][1], color="tab:green", ls=":", label=f"FEM {REF[c][1]:.2f}")
    ax.axhline(SPENCER[c], color="tab:orange", ls="-.", label=f"Spencer {SPENCER[c]:.4f}")
    ax.set_title(c); ax.set_xlabel("chord (m)"); ax.set_xlim(-.01, .27); ax.grid(alpha=.3); ax.legend(fontsize=7)
axs[0].set_ylabel("F")
fig.tight_layout()
for d in (os.path.join(HERE, "..", "figs"), os.path.join(HERE, "..", "..", "..", "..", "figs_report_20261206")):
    os.makedirs(d, exist_ok=True); fig.savefig(os.path.join(d, "e-limit-extrapolation.png"), dpi=130)
print("\n".join(L1))
