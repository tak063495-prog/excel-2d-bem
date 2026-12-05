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
