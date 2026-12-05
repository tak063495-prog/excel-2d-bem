# 2026-12-05b: DD-BEM すべり面探索の改善と V4〜V6 の再評価（PR #22 追補）

数値はすべてこのフォルダの JSON/ログからの転記（表は `make_tables.py` が生成する `TABLES.md`）。
**全体の達成は宣言しない。** V6（PR #16 判定器、無変更）は全ケース UNDETERMINED のまま。許容値の緩和・試験の省略はしていない。

## 比 R の定義
- 弾性 BEM の応力場（重力、平面ひずみ、E=14000, ν=0.3）を固定し、すべり線上で
  R = ∫(c + tanφ·σn) ds / ∫τ ds（σn 圧縮正、元の c, φ）。動的計画法（DP）で最小化した値。
- 斜面 Case1〜4 は eSPFEM 値（0.68 / 1.30 / 1.18 / 2.27）と比較し、事前固定の 5% 帯（POLICY acceptance_range）に入るかを見る。
- 帯荷重は q/c（Prandtl 2+π = 5.1416）。
- R は弾性応力のままの比であり、安全率 Fs ではない。V4/V5 の F は強度低減係数（c/F, tanφ/F）で、荷重段階であり安全率ではない。

## 結果の要約
### 項目1・局所細分化（`b1-slope-refine-composite.json`、合成積分則）
| ケース | 0.5 m reach6 | 0.25 m | 0.125 m | 0.0625 m | eSPFEM との差（0.0625 m） | 5% 帯 |
|---|---|---|---|---|---|---|
| Case1 | 0.69073 | 0.68557 | 0.68260 | 0.68197 | +0.29% | 内 |
| Case2 | 1.34970 | 1.34033 | 1.33706 | 1.33547 | +2.73% | 内 |
| Case3 | 1.15386 | 1.14424 | 1.14065 | 1.13900 | −3.47% | 内（ただし項目2参照） |
| Case4 | 2.33171 | 2.31097 | 2.30548 | 2.30357 | +1.48% | 内 |

### 項目2・Case3 の張り付き（`b2-case3-ranges.json`, `b2b-case3-decomp.json`）
- 探索範囲の端ではなく**深さ方向の下限（床）**に張り付く。範囲を広げても入口 x=2・出口 x=19 で同じ線（範囲端から外れる）、どの床高さでも最下段を通る（on_lowest_level=True）。Case1 は床に依存せず不変（R=0.69073）。
- 床を上げた変種: 床0 m R=1.15386（−2.22%、RPFEM 距離 2.57 m）、1 m 1.17638（−0.31%, 2.00 m）、2 m 1.18768（+0.65%, 1.08 m）、3 m 1.19047（+0.89%, 0.51 m）、3.5 m 1.19870（+1.58%, 0.50 m）。
- 原因の切り分け: 床0の線では駆動せん断の 59.1% が天端下（x<10、水平地盤部）で生じ、その 86.1% は水平地盤の静止土圧状態（K0=ν/(1−ν)=0.429）だけで再現される。水平地盤では破壊機構が存在しないので、これは**弾性応力場の初期偏差応力による見かけの駆動力**。c が支配的な Case3（c=20, φ=5°）では抵抗が長さに比例するのに対し、深い線ほどこの見かけの駆動が増えるため最深部が選ばれる。弾性降伏超過率も Case3 で 57.8%（y<2 m で 81.9%）。
- 対処（本追補では判定に使わず診断として記録）: 床 3 m で R と RPFEM 位置が整合（+0.89%, 0.51 m）。ただし床は恣意的なので、候補の選別は応力再配分後の面全体の限界で行うべき（次項）。採否は未決。

### 項目3・合力誤差（`b3-contact-residual.json`）
面の分割を細かくすると 1e-7 に近づく（Case1 4.5e-7、Case3 4.3e-7 など）が、許容値 1e-7 には未達。積分次数・xtol は効かず、分割の粗さで決まる。

### 項目4・帯荷重（`b4-footing-refine-composite.json`、領域半幅 4 m）
| BEM 要素 | 0.25 m 格子 | 0.125 | 0.0625 | 0.03125 | 0.015625 |
|---|---|---|---|---|---|
| 0.5 m | 5.2196 (+1.52%) | 5.0082 | 4.8664 | 4.8004 | 4.7793 (−7.05%) |
| 0.25 m | 5.4353 (+5.71%) | 5.2588 | 5.1666 (+0.49%) | 5.0939 | 5.0766 (−1.26%) |
| 0.125 m | 5.5409 (+7.77%) | 5.3831 | 5.3067 | 5.2431 | 5.2260 (+1.64%) |

探索格子を細かくすると下がり、BEM 要素を細かくすると上がる。最細格子での要素方向の差は 0.2973→0.1494（比 1.99、ほぼ1次）で、Richardson 外挿（診断値）は 5.377（+4.58%）。弾性応力のままの q/c は 5.14 より大きい値に向かう可能性があり、5.14 への収束は**確認できていない**。

### 項目5・V4/V5/V6（`b5-v5-v6.json`, `b5-onset.json`, `b6-whole-surface-*.json`）
- V5 の旧 F（Case1 0.42）は「面の一部が最初に滑る」低減率で、しかも開始点の決め方が循環していた。固着状態から求めた初滑り係数は Case1 0.2196、面全体の合力比は 0.6781。
- V5 再探索: Case1 PATH_CYCLE、Case2 ITERATION_CAP、Case3 UNRESOLVED_CONTACT、Case4 DIAGNOSTIC_FIXED_POINT（F=1.05、新 R 2.3582→2.3679）。V4 の受理は全ケース 0/1（力の残差 3.3〜5.1e-7 > 1e-7）。
- **評価量を面全体の限界に変更（`run_b6_whole_surface.py`、オプション扱い）**: 固定した面で F=R×(0.8…2.0) を前回のすべりから連続して追い、最初の非収束で 5 回二分。結果（F_stall = 収束した最後の F）:

| ケース / 面 | 弾性 R | F_stall | F_stall/R | その時の滑り節点 | eSPFEM 比 | V6 |
|---|---|---|---|---|---|---|
| Case1 / b5 の面 | 0.69180 | 0.60749 | 0.878 | 73/102 | −10.66% | UNDETERMINED |
| Case2 / b5 の面 | 1.35285 | 1.11187 | 0.822 | 32/84 | −14.47% | UNDETERMINED |
| Case3 / b5 の面（床0） | 1.15385 | —（0.8R=0.923 で既に非収束） | — | — | — | UNDETERMINED |
| Case3 / 床 3 m の面 | 1.19047 | 1.06770 | 0.897 | 75/105 | −9.52% | UNDETERMINED |
| Case4 / b5 の面 | 2.33644 | 2.00788 | 0.859 | 47/87 | −11.55% | UNDETERMINED |

  F_stall では一部の節点しか滑っておらず、非収束の理由はソルバーの停滞（scipy hybr "not making good progress"）。したがって **F_stall は面全体の限界とは確認できない**（下限側の診断値）。どの試行も力の残差が 1e-7 を超えるため受理 0 件、V6 は UNDETERMINED。

## 計算時間（この箱、8 vCPU を複数ジョブで共有したため上限値）
TABLES.md の「Timing summary」を参照。代表値: 弾性 BEM 1回 17〜19 s、すべり面 DP 探索 0.05〜0.1 s/回、局所細分化 1 ケース 200〜1,800 s（応力評価が支配的、FMM 化の余地）、V4 接触 34〜481 s（接触作用素の組み立てが支配的）、V5 96〜1,926 s。RPFEM（利用者 PC の Excel/VBA+DLL）は D07A 約 1,534 s、D03N 約 9,415 s。

## 合否
- 合格: 項目1/局所細分化で 4 ケースとも弾性比 R が 5% 帯内（ただし R は弾性比であり Fs ではない）。単体試験（test_b 9/9、test_b2b 2/2、test_search 2/2、test_contact 7/7）と回帰（regression/: P0 4/4、P1 18/18、P7 22/22、PR #16 判定器 52/52、いずれも同一コミットの別作業ツリーで実行）。
- 未達: 合力誤差 1e-7、帯荷重の格子×要素の同時収束、V5 の収束、面全体の限界の確定、V6 の判定（全ケース UNDETERMINED）。Case3 の深部張り付きは原因を特定したが未解決。

## 再現
リポジトリ直下で:
```
source .venv/bin/activate
bash validation/slip_surface_dd/2026-12-05b/run_all_b.sh            # b1〜b5（数時間）
export PYTHONPATH=$PWD/source/elastic_bem_unified OPENBLAS_NUM_THREADS=2
v=validation/slip_surface_dd/2026-12-05b
python -u $v/run_b5_onset.py
for k in 0 1 2 3; do python -u $v/run_b6_whole_surface.py --cases $k --label=-case$((k+1)); done
python -u $v/run_b6_whole_surface.py --cases 2 --label=-case3-floor3 --b2-variant "wide ranges, floor 3 m"
python -u $v/run_b2b_case3_decomp.py
python $v/test_b2b.py -v
python $v/make_tables.py && python $v/plot_b.py
git worktree add --detach /tmp/regr HEAD && bash $v/run_regressions_b.sh /tmp/regr   # 2026-12-05 の記録を上書きしない
```

## 図（figs/）
b1_slope_paths.png（細分化後のすべり線と RPFEM の上位10%エッジ）、b1_refinement_levels.png、b1_reach_sweep.png、b2_case3_variants.png、b3_contact_residual.png、b4_footing.png（Prandtl 機構との比較）、b4_footing_convergence.png、b5_v5_lines.png、b6_whole_surface_continuation.png。
