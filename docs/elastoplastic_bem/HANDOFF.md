# 弾塑性BEMへの拡張 — Codex引継ぎ
2026-12-04 / P0〜P7実装・回帰・回帰後静的レビュー完了。P8〜P19未完了。
基準コミット: 32c8d4c77fee92391bd8721098411315ab3b1282
対象: source/elastic_bem_unified (Python)。既存VBA/XLSM/配布ZIPは変更しない。

P0の現行結果: `validation/elastoplastic/P0/RESULTS.md` と `report.json`。
P1の現行結果: `validation/elastoplastic/P1/RESULTS.md` と `report.json`。
P2の現行結果: `validation/elastoplastic/P2/RESULTS.md` と各回帰報告。
P3の現行結果: `validation/elastoplastic/P3/RESULTS.md` と `report.json`。
P3追補（ゼロ強度平面応力の原点接線）: `validation/elastoplastic/P3/zero_strength_follow_up/RESULTS.md`。
P4の現行結果: `validation/elastoplastic/P4/RESULTS.md` と `final_static_review.json`。最終例外処理修正後に2D再回帰・静的再レビュー済み。3D成功経路のAST同一性を記録。
P5の現行結果: `validation/elastoplastic/P5/RESULTS.md` と `final_static_review.json`。内側Jv精度・入力検証の修正後に全2D/3D回帰と独立重力/塑性源回帰を再実行済み。
P6の現行結果: `validation/elastoplastic/P6/RESULTS.md` と `final_static_review.json`。72チェック通過。27セル適応と81セル一様支持の比較、全履歴の全点P2独立監査、履歴・再開・棄却・キャッシュ一致を確認。静的レビューで生成幾何エラー処理を修正し、3箇所の失敗注入後に再レビュー済み。3D成功経路とP4既定演算の同一性を実行可能なAST検査で保存。
P7の現行結果: `validation/elastoplastic/P7/RESULTS.md` と `final_static_review.json`。53グループ通過。重力・次数0/1/2塑性作用、2D/3D縮約連成、独立体積参照、既存互換、4規模×4塑性割合を検証。回帰後に報告文言2箇所を修正し、数値のbitwise一致と全モジュール演算AST一致を確認。FMMは明示選択のみ。測定した小規模群ではdenseが速く、自動切替・高速化を主張しない。固定支持、明示L/局所微分、全近接CSR、既存未知数/メモリ制限を保持。詳細は `P7_FMM.md`。
自己座標の精度追補: `validation/elastoplastic/self_coordinates/RESULTS.md`。P8境界細分化中に再現した短い自己要素の写像丸め・奇数Gauss仮組立の重なりを補修。58グループと回帰後レビューを通過。通常G/H行列のbitwise一致、独立自己積分、70桁3D幾何、曲面重力の全節点・並べ替え部分集合を確認。P8の合力・ベンチマーク/SRM gateは別であり未完了。
ユーザーから2026-12-04に、各段階の実装・回帰・再静的レビュー合格後のmainマージを明示承認済み。
その承認は未検証の後続段階を合格扱いするものではない。

## 目的
2D/3D多領域線形弾性BEMを、重力・Mohr–Coulomb弾完全塑性・材料混在・SRMへ拡張する。製品版では体積数値積分を避け、塑性状態を局所多項式で表現しその支持セル境界から積分する。内部状態点・支持セルの存在は許容する。外周境界だけで一般の履歴依存塑性が解けるとは主張しない。体積積分は独立検証用オラクルとして残す。
拡張前の基準は多段Chebyshev FMM（等価面KIFMMではない）、一定/二次境界要素、完全接着、Gauss/DE、dense/fmm/auto、体積力なし。有限閉領域のみ。重力・弾塑性・適応履歴の現状は上記P1〜P6報告を参照。半無限・穴・摩擦接触は別工程。単位 m,kN,kPa。
参照: ../../source/elastic_bem_unified/README_ja.md と VALIDATION_ja.md。2026-10-07記録の192 tri6・1152場節点・56遠方ペアで p4 相対演算誤差4.656e-6、p6 5.698e-8。組立+1作用23.78/27.24秒、dense26.21秒。これは総求解の高速化証明ではない。当時のWindows未検証記述は、現在のP0〜P6 Windows回帰記録で更新される。
## 作業規約
1. 現在のCodex作業ツリー・ブランチ・未コミット変更を確認。上書き/reset/force push禁止。PRブランチを安全に取得し既存作業と調整する。
2. THEORY → IMPLEMENTATION_PLAN → VALIDATION_PLAN → FMM_EXTENSION → specification.yaml の順に読む。P0から順番に実行。各段階の合格記録を残し、FAIL/未判定なら修正または停止理由を記録。未完了をPASSにしない。
3. 各Phaseで小規模独立参照、再現コマンド、入力、誤差、時間、ピークRSS、環境、SHA、失敗例を保存。既存許容値緩和禁止。新規閾値は計画値であり実測ではない。
4. mainへの段階別マージは上記ユーザー承認の範囲で、各段階の実装・回帰・再静的レビュー合格後に行う。未達はDraftを維持。VBA移植・GPU化は別承認。複数PCの同時編集は競合回避。
## 最初の作業
既存verify.py / verify_fmm3d.py / verify_curved3d.pyをPython環境で実行。WindowsではBLASスレッド固定、依存バージョンとCPUを記録。既存ログに記載のvalidation/ファイルが追跡されていない場合は再生成し欠落を報告。material.py kernels/gradients、operators.py Dense/FMM.apply、model.py solve_model/decode/apply/pre、precision.py fieldsの符号・局所項を監査しP0報告を作る。既存の apply(-t,u) を無視してSomigliana式をそのままコードに転記しない。

## 水圧連成の後続開発（P10〜P19）
ユーザー指定: 先行PR1の実装が完了した前提で計画する。ただし GitHub の PR #1 は取得できず、Issue #1 は別の大座標精度課題である。実際の先行ブランチ/コミットはCodex側で特定し、P0〜P9相当の実装・合格証拠を照合すること。合格済み機能は再実装せず再利用。不足のみ補う。P9のdry BEM gate通過後に HYDRO_COUPLING.md を読みP10〜P19へ進む。水圧連成は別のrelease gateを設け、dry solverを壊さない。既存の基準SHAは計画作成時点の参照であり、先行実装の完成SHAではない。

## P8 Case 1–4 追補（2026-12-04）
確定入力・原論文・参照Fsは [SRM_CASES_1_4.md](SRM_CASES_1_4.md) と [srm_cases_1_4.json](srm_cases_1_4.json) を参照。以前の入力取得待ち記述はこの追補に置き換える。Case1のFs<1、非関連流れ、同一履歴、静的BEMと動的eSPFEMの違いに注意。
