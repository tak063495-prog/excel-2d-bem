# HANDOFF T-7 (K0 差し引き検証) — 更新 2026-12-06 05:30 JST

- クローン: /workspace/excel-2d-bem-k0-20261206（ブランチ feature/slip-surface-dd-bem、他エージェントの探索コードは未編集）
- 実行中プロセス: `run_k0_search.py`（PID 283296 ほか、`k0/` 内、ログ k0-search.log、結果 k0-search.json、スクラッチ /workspace/k0_scratch/field_cache.npz）。
  中断されても k0-search.json の `done` 済みキー（variant/case）は再実行されない。再開: 
  `cd validation/slip_surface_dd/2026-12-06/k0; export PYTHONPATH=$PWD/../../../../source/elastic_bem_unified DD_WORKERS=4 OPENBLAS_NUM_THREADS=1; ../../../../.venv/bin/python -u run_k0_search.py >> k0-search.log 2>&1 &`
- 実行順: Case3 → Case1 → Case2 → Case4、各ケースで local-full, none, crest-full, local-shear, crest-shear。
- 完了後: `python make_tables_k0.py`（TABLES_K0.md と figs/k0_lines_overlay.png）、README_k0.md を書き、PR #22 本文に「追補 2026-12-06 K0 差し引き」を追記（最新本文を取得してから）。
- 完了済み（05:27 時点）: local-full/Case3, none/Case3（b1 を再現: 1.139003）, crest-full/Case3。
