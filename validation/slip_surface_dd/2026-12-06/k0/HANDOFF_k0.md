# HANDOFF T-7 (K0 差し引き検証) — 更新 2026-12-06 06:18 JST

- クローン: /workspace/excel-2d-bem-k0-20261206（ブランチ feature/slip-surface-dd-bem、他エージェントの探索コードは未編集）
- 作業ディレクトリ: validation/slip_surface_dd/2026-12-06/k0/
- 実行中プロセス: `run_k0_search.py`（06:06 JST 再開、PID 17704 とその子。止めない・起動し直さない）。ログ k0-search.log、結果 k0-search.json、スクラッチ /workspace/k0_scratch/field_cache.npz（リポジトリ外）。
  中断されても k0-search.json の `done` 済みキー（variant/case）は再実行されない。プロセスが本当に止まっているときだけ再開:
  `cd validation/slip_surface_dd/2026-12-06/k0; export PYTHONPATH=$PWD/../../../../source/elastic_bem_unified DD_WORKERS=6 OPENBLAS_NUM_THREADS=1; ../../../../.venv/bin/python -u run_k0_search.py >> k0-search.log 2>&1 &`
- 実行順: Case3 → Case1 → Case2 → Case4、各ケースで local-full, none, crest-full, local-shear, crest-shear。
- 完了後: `python make_tables_k0.py`（TABLES_K0.md と figs/k0_lines_overlay.png）、README_k0.md を書き、PR #22 本文に「追補 2026-12-06 K0 差し引き」を追記（最新本文を取得してから。他節は消さない）。
- 完了済み（06:17 JST、k0-search.json の done）:
  - local-full/Case3: R_元=1.299165, R_全=2.173661, min_y=3.9375, 張り付きなし, 1181 s
  - none/Case3: R=1.139003（b1 再現）, min_y=0.0625, 張り付きあり, 837 s
  - crest-full/Case3: R_元=1.499021, R_全=1.23692, min_y=0.0625, 張り付きあり, 693 s
  - local-shear/Case3: R_元=1.268922, R_全=2.200635, min_y=4.0, 張り付きなし, 324 s
  - crest-shear/Case3: R_元=1.407723, R_全=1.258852, min_y=0.625, 張り付きなし, 508 s
  - local-full/Case1: R_元=0.771247, R_全=1.104174, min_y=4.0, 張り付きなし, 47 s
- 進行中（06:17）: none/Case1（level1 まで）。残り: Case1 の none 以降、Case2 全方式、Case4 全方式。
- 観察（途中）: 局所深さの全差し引き（A）では Case3 の床張り付きが消えた（最深 y=3.94 m）。天端基準の全差し引き（B）では Case3 は依然として床に張り付く。達成は宣言しない。
