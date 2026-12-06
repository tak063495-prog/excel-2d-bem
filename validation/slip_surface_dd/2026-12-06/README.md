# 2026-12-06 whole-surface limit by path following (T-5) — status: INCOMPLETE

All F below are read from the JSON files listed. "Whole-surface limit" is used only for a path that ended in
PLATEAU (or PEAK) with every node sliding or open (mechanism). Everything else is a DIAGNOSTIC value.

## Code (source/elastic_bem_unified/elasticbem/slip_surface_dd/)
- path.py: ClosedInterface path following (mean-slip displacement control / Crisfield arc-length).
- opening.py: OpeningInterface (tension cut-off by complementarity). follow() = mean-slip control (kept);
  follow2() = Keller pseudo-arc-length (secant incl. gap increments, psi = rms slip incr/|dlambda| of the previous
  step, growth <= 1.2), node / mean control, floor_accept (step-relative), optional cohesive zone (gc) with CHKS
  smoothing continuation (mu_path -> 0; reported states mu = 0), branch_guard, gap_weight.
  Acceptance thresholds unchanged: contact report 1e-8, force gate 1e-7 (force_balance).

## Verified
| case | method | F | reference | rel | nodes | file |
|---|---|---|---|---|---|---|
| block | follow2 arc-length | 1.4000000031 | 1.4 (analytic) | 2.2e-9 | 12/12 sliding | c2e-follow2-run1.json |
| planar c=0 phi35 | follow2 arc-length | 1.1670119 | 1.1670126 (exact) | -5.7e-7 | 86+1 open /87 | c2e-follow2-run1.json |
| planar c=0 phi5/25/35 | follow (mean slip), recheck after opening.py edits | — | exact | -9.99e-7 | 83+4/87 | c2-verify-opening-recheck1.json |
| planar Case1 c,phi (tension cut-off) | follow2 arc-length | 1.050268 (PLATEAU) | LE 1.090259 (upper) | -3.67% | 77+10/87 | c2e-follow2-run1.json |

## Added 2026-12-06 (session 3)
| planar Case4 c,phi (tension cut-off + crack_on_cycle) | follow2 arc-length | peak 2.997135; post-peak mechanism plateau 2.989445 (78+9/87) | LE 3.055901 (upper) | -1.92% (peak) | at peak 77+8/87, 1 crack (node 5) | c4b-crack-run2-peak15.json (re-checked after the control change: c4b-crack-run3-relctl.json) |

Diagnosis of the Case4 stop without cracks: diag-c4a-turning-case4.json (node 5 at the opening front toggles
closed-sliding <-> open; c -> 0 jump). Slopes with --crack: c3-slopes-f2crack-case*.json and diag-c4c-slope-*.json
(still DIAGNOSTIC; see HANDOFF_20261206.md).

## Session 4 (2026-12-06 06:2x JST)
- Correction: c4b-crack-run3-relctl / c2e-follow2-run3-relctl were not run with a relative control equation (that
  code was lost in a box replacement before commit); they are plain re-runs. Final re-check with the current code:
  c4b-crack-run5-session4.json, c2e-follow2-run5-session4.json (same numbers as above).
- Cut-end node response (diag-c5a-end-nodes-case1..4.json): opening relieves compression at every node, no non-positive
  diagonal or 2x2 principal minor -> the end nodes are not ill-posed by themselves.
- Slope Case1 (diag-c5b-*, diag-c5c-*): stops at F 0.581126 (74/147 sliding); node 144 cracks; gradual cohesion release
  stalls at factor 0.869; forcing it open gives penetration -> suspected non-existence of the coupled friction/opening
  solution at that state. DIAGNOSTIC.

## Not resolved (DIAGNOSTIC values)
- planar Case4 c,phi: tension cut-off stops at 2.917151 (Newton cycling; LE 3.055901, -4.54%); cohesive zone gc=1e-3 m
  reaches 2.934140 then the root unloads (at peak 70 sliding + 9 open / 87, not a mechanism). Debond variants stall at
  2.76937; Case1 debond 0.97052. c2e-follow2-run1, c2f-cohesive-zone-run2-cz, -run3-cz-guard.
- slopes Case1-4 (refined lines): c3-slopes-f2-case*.json (plain cut-off; all FAILED early: 0.2236 NaN-fixed later,
  1.0777, 0.7016, 2.0015) and c3-slopes-f2cz-case*.json (gc 1e-3, mu 1e-6,1e-8: Case1 PEAK 0.645537 not a mechanism,
  Case2 FAILED 1.294912 with 100+14/120, Case3 FAILED 0.729301, Case4 spurious branch F->0). V6 UNDETERMINED (1e-7 and 1e-5).
- Not produced: tolerance-sensitivity table (needs whole-surface F), candidate re-selection, V5/V6 re-judgement.
  k0/ directory absent at 05:15 JST.

## Figures
figs/c2-planar-F-slip.png, figs/c3-slopes-F-slip.png (copies in figs_report_20261206/). make_figs_c.py.

## Reproduce
```
cd <repo>; source .venv/bin/activate; export PYTHONPATH=$PWD/source/elastic_bem_unified OPENBLAS_NUM_THREADS=4
cd validation/slip_surface_dd/2026-12-06
python run_c2_verify_opening.py c2-verify-opening-recheckN.json
python run_c2e_follow2.py c2e-follow2-runN.json            # refuses existing names
C2F_CZ=1 [C2F_GUARD=1] [C2F_GAPW=0] python run_c2f_cohesive_zone.py c2f-...json
python run_c3_slopes.py --cases 0 --tag=-NAME [--gc 1e-3 --mu 1e-6,1e-8] [--debond]
python make_figs_c.py
```
superseded/ holds killed or wrong runs (kept as evidence). HANDOFF_20261206.md (repo root) has the step log.

## Session 5 (06:30-06:55 JST): no tension cut-off (main condition for comparison with FEM)
The reference FEM is computed without a tension cut-off, so the no-cut-off results are the main comparison; the
tension-cut-off results are listed only as a reference. eSPFEM's tension treatment is not known.
`OpeningInterface.follow2(..., tension=...)`: `"cutoff"` (default, unchanged), `"closed"` (the interface never opens,
slip only by Mohr-Coulomb friction + cohesion, strength c + tan(phi)<p>), `"mc_cap"` (Mohr-Coulomb with the tension
truncated at the apex c*cot(phi): closed while p >= -c cot(phi), strength c + tan(phi) p, an open node carries
-c cot(phi) and no shear). Also `pivot_march=(h0,hmin,hmax)` (after the arc-length Newton fails, march F upward by
active-set pivoting; no state even at F(1+hmin) -> status PIVOT_LIMIT). Default results re-checked unchanged:
c2e-follow2-run6-tensionopt (block 1.4000000031, c0 -5.7e-7), c4b-crack-run6-tensionopt (Case4 2.997135, Case1 1.050268).
Table: c7-tension-table.md / .json (make_table_c7.py); runs: run_c7_tension.py -> c7-tension-{planar,slope}-*.json.

- planar (rigid-wedge LE 1.090259 / 3.055901): mc_cap Case1 PLATEAU 1.090258 (-5.9e-7), Case4 PLATEAU 3.055899 (-7.3e-7);
  closed 1.091173 (+0.08 %) / 3.059910 (+0.13 %); 87/87 sliding, force residual 2.3e-7 (cut-off: 1.050268 / 2.997135).
- slopes, closed: no limit. F rises without bound with all nodes sliding (F > 800 at 0.6-0.8 m mean slip, tension up
  to 12 MPa, force residual up to 2e-4): a curved line cannot move as a rigid body without opening or penetration.
- slopes, mc_cap (DIAGNOSTIC, no mechanism): the arc-length Newton fails from step ~23-25 and active-set pivoting finds
  no state above F(1+1e-5) (PIVOT_LIMIT) with one node open at the apex and 23/147, 37/120, 3/264, 24/120 nodes
  still sticking. Case1 0.644863 (FEM 0.69 -6.5 %), Case2 1.185440 (-12.8 %), Case3 2.331606 (+94 %; c 20, phi 5:
  apex 229 kPa, 260/264 sliding, locked like "closed"), Case4 2.188559 (-4.0 %). Force residual at the stop
  6e-6 to 1.8e-5 (> 1e-7 gate, >= 1e-6). The run without pivot march stops at the step cap with nearly the same F.
- Therefore no whole-surface limit for the slopes in either no-cut-off form; tolerance table, candidate re-selection
  and V5/V6 not run (they need a whole-surface F).
- regression/test_tension.py (block equal in all three modes; stored planar values) + test_contact/test_search OK.

## Session 6 (07:00-07:45 JST): lines replaced by a circle / log-spiral (user decision), folder d/
Main condition: tension="mc_cap" (FEM has no tension cut-off); closed and cutoff are reference only.
- d1 (run_d1_fit.py, common_d.py -> d1-fit-lines.json): circle and log-spiral r = r0 exp(theta tan(phi)) (phi of the case;
  r grows toward the exit, i.e. the dilatant upper-bound orientation) through the fixed entry and exit, least squares
  in the single free parameter (sweep angle). Candidates: b1-refined + K0 method A (local-full, local-shear;
  k0/k0-candidate-lines.json). Max deviation from the original line: b1 Case1/2/4 0.06-0.13 m (already near circular),
  b1 Case3 (floor line) 2.1 m, K0 lines 0.23-0.63 m. Elastic ratio R on every fit is in d1/d-table.
- d3 (run_d3_le.py, le_d.py -> d3-le-run2.json): Spencer (force + moment equilibrium, any shape; reproduces the planar
  rigid-wedge LE within 2e-6, regression/test_d.py), Bishop simplified (reference), log-spiral kinematic upper bound with
  the consistent phi_F. d3-le.json = first run (Spencer start-point failures on Case3 K0 circles).
- d2 (run_d2_dd.py): DD path following on all 24 fitted curves (mc_cap). Every curve reaches a full mechanism (all nodes
  sliding). After it F keeps rising slowly; the rise rate is proportional to the chord of the polyline (0.25 -> 0.125 ->
  0.0625 m halves it each time: kinematic incompatibility of straight chords under rigid rotation; the BEM spacing alone
  does not change it, d2-Case4-...-h0.125). Hence F = F at mechanism formation, refined in the chord (d4).
  The PLATEAU status printed by these runs comes from tiny steps (per-step tolerance) and is not used.
  opening.py follow2 mech_switch (default False): after the mechanism, a failing arc-length step switches to mean-slip
  control (before the pivot fallback, which produced all-stick unloading states; earlier runs in pass1-nomech/,
  pass2-mechswitch-v1/). Planar established values re-checked after each change: unchanged.
- V5 (re-selection by the redistributed whole-surface limit, minimum F at mechanism, chord 0.25): Case1 b1 circle,
  Case2 b1 circle (K0 local-shear circle equal to 1e-5), Case3 K0-A local-shear circle, Case4 b1 circle. Circles are
  always slightly below the log-spirals (the DD slip is non-dilatant, so the spiral cannot rotate rigidly either).
- d4 (make_tol_d.py -> d4-tolerance-v5v6.md): selected curves, F at mechanism for chord 0.25 / 0.125 / 0.0625 m and the
  linear chord->0 extrapolation:
  Case1 0.685832 / 0.684235 / 0.683480 / 0.682724; Case2 1.320109 / 1.317942 / 1.316726 / 1.315509;
  Case3 1.189561 / 1.186275 / 1.184749 / 1.183223; Case4 2.281893 / 2.277654 / 2.275639 / 2.273624.
  At chord 0.0625: vs eSPFEM +0.51 / +1.29 / +0.40 / +0.25 %, vs FEM -0.94 / -3.18 / -1.27 / -0.19 %, vs Spencer on the same
  circle +0.55 / +0.40 / +0.79 / +0.44 %. All inside [eSPFEM, FEM] (reference_comparison distance 0, tier excellent).
- Force residual at the mechanism is proportional to the chord: 2.1-2.6e-5 (0.25), 1.1-1.5e-5 (0.125), 5.6-8.0e-6 (0.0625).
  1e-6 is not reached; the estimated F difference between the 1e-5 and 1e-6 levels is 0.18 / 0.10 / 0.21 / 0.11 % (>= 0.1 %)
  -> tolerance NOT relaxed. V6 strict (1e-7): no state qualifies -> UNDETERMINED. PR16 gate (assess_srm) with only the
  evidence actually available: UNDETERMINED in all cases (missing model/limit/history evidence fields).
- References on the selected circles: closed: F at mechanism 0.686846 / 1.325396 / 1.190586 / 2.292685, then F rises without
  bound (no limit); cutoff: Case1 STEP_CAP 0.646693 (87+1/168), Case2 1.196793, Case4 2.104779 (no convergence, no
  mechanism) -> diagnostic; Case3 cutoff run see d2-Case3-k0-A-local-shear-circle-cutoff.log.
- Figures: figs_report_20261206/d-lines-overlay.png (original lines, circles, log-spirals, RPFEM top-decile jumps, selected),
  d-F-slip.png. Tables: d/d-table.md, d/d4-tolerance-v5v6.md. Regression: test_contact, test_search, test_tension, test_d OK.

## Session 7（07:55〜10:05 JST）：弦の細分化、Dense 基準、面全体の限界の決定
- 弦を細かくして合力誤差を詰める計算をしました。弧長制御で機構まで届いたのは 0.0625 m までです。0.03125／0.015625 m は、弧長制御でも平均すべり制御でも出だしで止まりました。09:56 JST のユーザー決定で中止しています（未解決で保留。Case1 ch0.015625-mean は行列の組み立て中に停止し、ログに理由を記載）。
- 合力誤差は界面パネルの大きさにほぼ比例します（0.25 m で 2.0〜2.5e-5、0.125 m で 1.0〜1.5e-5、0.0625 m で 5.6〜8.0e-6）。機構ができた後の F の上がり方も、弦長に比例して小さくなります（傾き ÷ 弦長がほぼ一定）。
- **面全体の限界の定義（ユーザー決定）**：弧長制御で機構ができた時点の F を、0.125 m と 0.0625 m の 2 点から弦長 0 へ線形外挿した値です。
  - Case1 **0.68**（0.6827）、Case2 **1.32**（1.3155）、Case3 **1.18**（1.1832）、Case4 **2.27**（2.2736）。
  - eSPFEM との差は +0.40／+1.19／+0.27／+0.16%、FEM との差は −1.05／−3.27／−1.40／−0.28%、同じ円弧での Spencer 法との差は +0.44／+0.30／+0.66／+0.35% です。
- **V5・V6**：判定基準は「外挿した F が [eSPFEM, FEM] の 5% 判定の範囲に入ること」です（ユーザー決定、合力誤差 1e-7 は条件から外し、参考値にしました）。4 ケースとも距離 0（excellent）で、**合格**です。
  - 合力誤差 5.6〜8.0e-6（0.0625 m）が F に与える影響は 0.1〜0.2% 程度で、小数第 2 位には影響しません。外挿値の組による違いは 0.009〜0.026% です。Case2 の 1.3155 は四捨五入の境目に近い値です。
- 表は `dense_reference/e-limit-final.md`、図は `figs/e-limit-extrapolation.png`（`figs_report_20261206/` にも同じ図）です。
- **11 時台更新（ユーザー承認 10:59 JST）**：弧長制御の出だしの修正 B（`arcstart/HANDOFF_arcstart.md`）後のコードの値に差し替えました。Case1 **0.68**（0.6827）、Case2 **1.32**（1.3153）、Case3 **1.18**（1.1831）、Case4 **2.27**（2.2732）。eSPFEM との差 +0.40／+1.17／+0.26／+0.14%、FEM との差 −1.05／−3.29／−1.41／−0.30%、Spencer との差 +0.44／+0.28／+0.65／+0.33%。V5・V6 は 4 ケースとも合格（距離 0）。上の行の値は修正 B 前として残します（`dense_reference/*-preB.*`）。Case1 弦 0.03125 m は参考（F_mech 0.683133、0.0625／0.03125 m からの外挿 0.682786）。この行の値（と Case3 の K0 方式 A の面）は、下の T-9 確定値に差し替える前の旧版です。

- **T-9 確定値（ユーザー承認 2026-12-06 12:51 JST）**：K0 なし、4 ケース同じ規則、共通候補 181 面、修正 B コード。外挿した限界 F が最小の面を選びました。Case1 G177 **0.68**（0.6827）、Case2 G121 **1.31**（1.3128）、Case3 G077 **1.19**（1.1854）、Case4 G093 **2.27**（2.2699）。V5・V6 は 4 ケースとも合格。表と図は `g/g-limit.md`、`figs/g-selected-surfaces.png`、`figs/g-extrapolation.png`。以前の Case3＝K0 方式 A の行（1.1831）は旧版として `dense_reference/e-limit-final.md` に残しています。注意点（確認）：同じ DD 規則で解いた旧 K0-A 円弧は 1.1831 で、今回より 0.2% 低い。格子の粗さ（入口間隔 2 m、角度間隔 20°）が原因と考えています（推定）。新しい円弧の Spencer 値は未計算です。
- Dense 基準は `dense_reference/` です（README「FMM 化の照合基準（Dense）」、照合する弦長は 0.25／0.125／0.0625 m、`SHA256SUMS.txt`）。
- コードの変更：`gravity.boundary_rhs` を `GRAVITY_WORKERS` で並列化しました（結果は完全に一致、約 7 倍速い）。`follow2` はステップごとの状態マスクを記録します。`run_d2_dd.py` には `CONTROL`、`DUMP_DIR`、`INTERFACE_SPACING`、`GRADING` を追加しました。平面・ブロックの既確定値は変わっていません。
- 回帰テスト：test_contact、test_search、test_tension、test_d、新規の test_e（重力項の並列化で結果が同じこと、限界値と V5/V6）がすべて OK（ece7b3f、`regression/*-ece7b3f-e.log`）。
- 弧長制御の出だしの失敗（保留）：予測子の λ が負になることが原因と推定されます。修正案 B（予測した λ ≤ 0 のときだけ弧長を制限する）は dbg_start を通過し、既存の結果と全桁一致しました。保存先は /workspace/excel-2d-bem-arcstart-wt-20261206 の a26e74a と validation/slip_surface_dd/2026-12-06/arcstart/ で、本体には取り込んでいません。平均すべり制御の出だしの失敗は別の原因で、調べていません。
