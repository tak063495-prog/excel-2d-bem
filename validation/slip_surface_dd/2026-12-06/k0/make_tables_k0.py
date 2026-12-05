"""Tables (TABLES_K0.md) and figures (figs/) from k0-search.json. Values are transcribed from the JSON only."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "k0-search.json").read_text())
RUNS = D["runs"]
CASES = ["Case1", "Case2", "Case3", "Case4"]
ORDER = ["none", "local-full", "local-shear", "crest-full", "crest-shear"]
LABEL = {"none": "従来（差し引きなし）", "local-full": "A: 局所深さ・全差し引き", "local-shear": "A': 局所深さ・せん断のみ",
         "crest-full": "B: 天端基準・全差し引き", "crest-shear": "B': 天端基準・せん断のみ"}


def pct(x):
    return f"{x * 100:+.2f}%"


def main():
    out = ["# K0 差し引き検証の表（make_tables_k0.py が k0-search.json から生成）", "",
           f"K0 = ν/(1−ν) = {D['meta']['K0']:.4f}, γ = {D['meta']['gamma']}。R は「選んだ線」を 0.05 m 以下の部分線分で再積分した値（dense）。",
           "R_元 = 元の弾性応力で評価、R_選 = 線の選択に使った定義で評価（A/B は差し引き後応力、A'/B' はせん断のみ差し引き）。",
           "R_全 = 差し引き後応力（τ・σn とも）で評価。eSPFEM 比は R_元 に対する値。", ""]
    out += ["## 1. 比 R と線形状", "",
            "| ケース | 方式 | R_DP(選択定義) | R_選 | R_元 | R_元の eSPFEM 比 | R_全 | R_全の eSPFEM 比 | 入口 x | 出口 x | 最深点 (x, y) | 床張り付き | RPFEM 距離 m | 壁時間 s |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for case in CASES:
        for v in ORDER:
            r = RUNS.get(f"{v}/{case}")
            if not r:
                continue
            i = r["indicators"]
            dp = r["levels"][-1]
            out.append(f"| {case} | {LABEL[v]} | {r['final_ratio_dp']:.5f} | {r['final_ratio_selection_def_dense']:.5f} | "
                       f"{r['ratio_original_elastic_dense']:.5f} | {pct(r['rel_espfem_original'])} | "
                       f"{r['ratio_full_subtracted_dense']:.5f} | {pct(r['rel_espfem_full_subtracted'])} | "
                       f"{dp['entry_m'][0]:.3f} | {dp['exit_m'][0]:.3f} | ({i['deepest_point_m'][0]:.2f}, {i['deepest_point_m'][1]:.3f}) | "
                       f"{'あり' if i['on_floor'] else 'なし'} (min y={i['min_y_m']:.3f}) | {r['rpfem_weighted_distance_m']:.2f} | {r['wall_s']:.0f} |")
    out += ["", "## 2. b2b 同様の駆動せん断の内訳（選んだ線、midpoint 則・部分線分 ≤ 0.1 m）", "",
            "| ケース | 方式 | 線長 m | y<1 m の線長 m | 天端下(x<10)駆動割合 元応力 | 天端下駆動割合 差し引き後 | 全駆動 元応力 | 全駆動 差し引き後 |",
            "|---|---|---|---|---|---|---|---|"]
    for case in CASES:
        for v in ORDER:
            r = RUNS.get(f"{v}/{case}")
            if not r:
                continue
            i = r["indicators"]
            a = i["zones"]["all"]
            out.append(f"| {case} | {LABEL[v]} | {i['length_m']:.2f} | {i['length_below_y1_m']:.2f} | "
                       f"{i['crest_drive_share_elastic'] * 100:.1f}% | {i['crest_drive_share_subtracted'] * 100:.1f}% | "
                       f"{a['elastic']['drive']:.2f} | {a['subtracted']['drive']:.2f} |")
    out += ["", "## 3. 反復履歴（最終レベルの DP 比）", "", "| 実行 | レベル別の R_DP |", "|---|---|"]
    for k, r in RUNS.items():
        last = {}
        for lv in r["levels"]:
            last[lv["level"]] = lv["ratio"]
        out.append(f"| {k} | " + ", ".join(f"L{a}: {b:.5f}" for a, b in last.items()) + " |")
    s = D.get("stress", {})
    out += ["", f"応力評価: {s.get('evaluated_targets')} 点, 求積収束: {s.get('quadrature_converged')}, 未収束 {s.get('unconverged_targets')}, "
            f"評価の壁時間 {s.get('stress_wall_seconds', 0):.0f} s（全方式・全ケースで共有キャッシュ）。"]
    (HERE / "TABLES_K0.md").write_text("\n".join(out) + "\n")


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig_dir = HERE / "figs"
    fig_dir.mkdir(exist_ok=True)
    ground = np.asarray(D["meta"]["ground"])
    styles = {"none": ("k", "-", 2.2), "local-full": ("tab:red", "-", 1.6), "local-shear": ("tab:orange", "--", 1.4),
              "crest-full": ("tab:blue", "-", 1.6), "crest-shear": ("tab:cyan", "--", 1.4)}
    plt.rcParams["font.family"] = ["Noto Sans CJK JP", "IPAexGothic", "DejaVu Sans"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.5))
    for ax, case in zip(axes.ravel(), CASES):
        ax.fill_between(ground[:, 0], ground[:, 1], 0, color="#eeeeee")
        ax.plot(ground[:, 0], ground[:, 1], "k", lw=1)
        for v in ORDER:
            r = RUNS.get(f"{v}/{case}")
            if not r:
                continue
            line = np.asarray(r["levels"][-1]["line_m"])
            col, ls, lw = styles[v]
            ax.plot(line[:, 0], line[:, 1], color=col, ls=ls, lw=lw,
                    label=f"{LABEL[v]}  R元={r['ratio_original_elastic_dense']:.4f}")
        ax.set_title(case)
        ax.set_xlim(0, 20)
        ax.set_ylim(-0.3, 10.5)
        ax.set_aspect("equal")
        ax.grid(alpha=.3)
        ax.legend(fontsize=7, loc="lower left")
    fig.suptitle("K0 初期応力の差し引き有り・無しで選ばれたすべり線（0.0625 m 細分化後）")
    fig.tight_layout()
    fig.savefig(fig_dir / "k0_lines_overlay.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    main()
    figures()
