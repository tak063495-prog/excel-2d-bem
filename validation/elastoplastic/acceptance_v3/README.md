# 用途別判定 v3 の実装と移行

PR17のschema 3を読み、円筒の応力L2 2%、変位L2 1%、塑性域半径・累積散逸・分割間差2%を評価する。SRMはPR16のschema 2判定器をそのまま呼び出す。旧25点の誤差と面積重み付き離散L2は別の指標であり、旧gate_statusは上書きしない。

判定器は証拠の集計器である。履歴、正の固定重み、参照条件、圧力法線、完全被覆、積分収束、独立点診断、半径・円周・幾何の各3段階収束のレビューを別途必要とする。これらの確認フラグはレビュー済みの証拠に基づいて入力する。未知の項目を推定してTrueにしない。必要証拠が不足すればUNDETERMINED、証拠が揃って出力量目標を超過すればFAIL、全要件を満たせばPASSとする。NOT_RUNとSKIPPED_BUDGETも区別する。

境界・構成則・局所残差1e-8、合力1e-7を維持する。緩和プロファイル、非有限値、不正型、未検証の積分、非単調収束の未検討、重複分割ID、欠損履歴からPASSを生成しない。P9〜P19の判定器とソルバーは未実装としてNOT_RUNを返す。依存DAGを有効化せず、どの判定結果にもrelease_authorized=falseを付ける。

再現コマンド（リポジトリのルートから）:

```powershell
python validation/elastoplastic/acceptance_v3/verify_acceptance.py
python validation/elastoplastic/P8/BEM-first/verify_srm_acceptance_v2.py
python validation/elastoplastic/acceptance_v3/assess.py --phase P8 --feature cylinder --evidence evidence.json --output new_assessment.json
```

CLIは既存出力への上書きを拒否する。`regression.json`は境界値・異常入力・strict残差・未対応機能・依存関係保全の回帰記録。`static_review.json`は回帰後の静的レビュー。数値実測と収束研究は`cylinder/`へ追加し、その証拠が揃うまでP8全体の合格を宣言しない。P0〜P7の仕様、既定許容値、既存gateは変更していない。

## 追補A1：SRM専用プロファイル `srm_v3`（2026-12-05 ユーザー承認）
SRM判定（`P8/srm`）に限り、`p8_p19_validation_policy_v3.json`の`adopted_profiles.srm_v3`（全体1e-5、局所MC 1e-8、合力1e-4）を受け付ける。採用の条件は、より厳しい許容値での別実行（全体・合力とも1/10以下、strictでも可）とのFs差が0.5%以内、同じ根の分類・限界手法・機構、局所MC 1e-8以下であり、証拠が欠ければUNDETERMINEDとなる。円筒・他の機能・P0〜P7・FMM既定はstrictのままで、`srm_v3`を指定すると`SRM_PROFILE_NOT_APPLICABLE_TO_THIS_FEATURE`が付く。`srm_acceptance.assess_srm`は`profile_policy`を渡されない限り従来どおりstrictのみで、旧記録は上書きしない。

```powershell
python validation/elastoplastic/acceptance_v3/verify_srm_profile.py
```
出力は新規の`srm_profile_regression.json`（既存なら上書きを拒否）。保存済み証拠の再判定は`srm_profile_reassessment.json`（全ケースUNDETERMINED）。
