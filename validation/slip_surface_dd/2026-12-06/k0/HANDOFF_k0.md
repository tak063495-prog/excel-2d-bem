# HANDOFF T-7 (K0 差し引き検証) — 完了 2026-12-06 07:00 JST

- クローン: /workspace/excel-2d-bem-k0-20261206（ブランチ feature/slip-surface-dd-bem）。探索の本体ソースは未編集。
- 証拠: validation/slip_surface_dd/2026-12-06/k0/（README_k0.md, TABLES_K0.md, k0-search.json, k0-candidate-lines.json, figs/k0_lines_overlay.png）
- 計算: 20/20 完了（5方式×Case1〜4）。プロセス PID 17704 は 06:56 JST に終了。
- 要点（達成は宣言しない）:
  - A（局所深さ・全差し引き）で Case3 の床張り付きは消えた（最深 y=3.94 m、RPFEM 距離 2.775→0.617 m）。
  - その線の R_元は 1.299（eSPFEM 1.18 に対し +10.10%）で、なしの 1.139（−3.47%）より参照から離れる。
  - B（天端基準・全差し引き）は Case1〜4 すべてで床に張り付く。
  - none は b1 を再現。
- 次: 弧長制御側が面全体の限界を取れたら、k0-candidate-lines.json の none と A の線を再配分後の限界で比較する。
