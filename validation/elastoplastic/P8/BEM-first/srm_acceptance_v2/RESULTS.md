# SRM合格基準v2の実装と再評価

PR #16の判定器を実装し、参照範囲との距離、物理残差、限界判定、履歴接続、独立診断、離散化・増分感度を評価した。既存4ケースのFsはすべて未確定で、v2による判定もUNDETERMINEDとなる。

| Case | 保存されている離散平衡根F | 参照範囲からの距離 | Fs |
|---|---:|---:|---|
| 1 | 0.845 | 22.46% | 未確定 |
| 2 | 1.70 | 25.00% | 未確定 |
| 3 | 1.216067 | 1.34% | 未確定 |
| 4 | 2.90 | 27.19% | 未確定 |

上の距離は平衡根に対する数値比較である。限界点・機構と履歴の確認が揃ってから安全率を判定する。各Caseの両参照手法に対する符号付き相対差は[再評価データ](historical_assessment.json)に保存した。

参照距離1%、3%、5%、10%の両側の境界値をDecimalで照合した。未収束、平衡根、欠損、過大評価の独立確認不足、材料変更、関連流れ、硬化、粗い探索、非単調な離散化、未収束離散化、機構を支配する未解決違反、緩和プロファイルが不正に合格しないことを[回帰](regression.json)で確認した。

独立点の最大値1%はSRM単独の合否条件から外した。最大・RMS・面積重み付きRMS・分位点・降伏超過の面積割合と、機構への影響の評価は必要となる。判定器の定性的な確認フラグには、対応する分析とレビューの裏付けが必要である。増分依存性の収束評価もレビュー入力として記録する。

境界・構成・局所の1e-8、合力の1e-7を既定として評価する。円筒と他の変形ベンチマークの基準は各々の判定で管理する。旧gate_status.jsonの計測値は保全した。

リポジトリのルートから再現できる。

```powershell
python validation/elastoplastic/P8/BEM-first/verify_srm_acceptance_v2.py
python validation/elastoplastic/P8/BEM-first/assess_srm_v2.py --case Case1 --evidence validation/elastoplastic/P8/BEM-first/srm_acceptance_v2/Case1_historical_evidence.json --out $env:TEMP/Case1_assessment_v2.json
```

[判定器](../../../../../source/elastic_bem_unified/elasticbem/srm_acceptance.py) · [回帰後の静的レビュー](static_review.json)
