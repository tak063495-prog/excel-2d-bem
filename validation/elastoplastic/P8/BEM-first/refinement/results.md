# 同一荷重経路での細分比較

## 円筒

四つの受理増分を面積と応力・塑性ひずみテンソルから再集計した。元の16角分割の累積散逸誤差は1.699%。
誤差は理論解との相対差。大増分との差は負荷係数0.5から1への一回の増分で再計算した散逸との相対差。

| 試行 | 状態点 | 散逸 | 応力 | 変位 | 塑性域半径 | 大増分との差 |
|---|---:|---:|---:|---:|---:|---:|
| [cylinder32-corrected](cylinder32-corrected/report.json) | 640 | 0.476% | 1.666% | 0.078% | 0.098% | 2.46e-13 |
| [cylinder32-r24](cylinder32-r24/report.json) | 768 | 0.632% | 0.906% | 0.083% | 0.516% | 1.83e-12 |
| [cylinder32-r27](cylinder32-r27/report.json) | 864 | 0.531% | 1.142% | 0.077% | 0.175% | 2.42e-12 |
| [cylinder32-band](cylinder32-band/report.json) | 768 | 0.522% | 0.219% | 0.072% | 0.363% | 4.58e-12 |
| [cylinder40-band](cylinder40-band/report.json) | — | UNDETERMINED | — | — | — | — |

### 同じ25点での解の変化

| 分割の比較 | 応力 | 変位 |
|---|---:|---:|
| cylinder_incremental_dissipation -> cylinder32-corrected | 2.159% | 0.172% |
| cylinder_incremental_dissipation -> cylinder32-r24 | 0.467% | 0.167% |
| cylinder32-corrected -> cylinder32-r24 | 2.556% | 0.005% |
| cylinder_incremental_dissipation -> cylinder32-r27 | 1.630% | 0.173% |
| cylinder32-r24 -> cylinder32-r27 | 2.051% | 0.006% |
| cylinder_incremental_dissipation -> cylinder32-band | 0.703% | 0.178% |
| cylinder32-r27 -> cylinder32-band | 0.937% | 0.006% |
| cylinder32-r24 -> cylinder32-band | 1.106% | 0.012% |

## 斜面

基準と各試行を、実際に受理した共通の荷重経路で比較した。途中で停止した系列は受理済みの段階数を示す。Fsは全Caseで未確定。

| 試行 | 受理段階／基準段階 | 50点最大・元の解 | 50点最大・今回 | 元の3点・今回 | 停止理由 |
|---|---:|---:|---:|---:|---|
| [Case3-fixed-L3-corrected](Case3-fixed-L3-corrected/holdout/report.json) | 5/5 | 17.361% | 17.361% | 12.533% |  |
| [Case3-fixed-L4-corrected](Case3-fixed-L4-corrected/holdout/report.json) | 5/5 | 17.361% | 15.281% | 11.139% |  |
| [Case1-corrected-L5](Case1-corrected-L5/holdout/report.json) | 5/5 | 15.856% | 13.515% | 9.239% |  |
| [Case2-corrected-L5](Case2-corrected-L5/holdout/report.json) | 5/5 | 12.169% | 7.877% | 3.845% |  |
| [Case3-corrected-L5](Case3-corrected-L5/holdout/report.json) | 5/5 | 17.361% | 28.208% | 4.203% |  |
| [Case4-corrected-L5](Case4-corrected-L5/holdout/report.json) | 6/6 | 11.093% | 8.374% | 4.514% |  |
| [Case1-adaptive](Case1-adaptive/holdout/report.json) | 5/5 | 15.856% | 11.492% | 11.492% |  |
| [Case2-adaptive](Case2-adaptive/holdout/report.json) | 5/5 | 12.169% | 6.667% | 6.667% |  |
| [Case3-adaptive](Case3-adaptive/holdout/report.json) | 4/5 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |
| [Case4-adaptive](Case4-adaptive/holdout/report.json) | 6/6 | 11.093% | 6.987% | 6.492% |  |
| [Case1-linear](Case1-linear/holdout/report.json) | 5/5 | 15.856% | 15.856% | 11.383% |  |
| [Case2-linear](Case2-linear/holdout/report.json) | 5/5 | 12.169% | 12.169% | 9.134% |  |
| [Case3-linear](Case3-linear/holdout/report.json) | 5/5 | 17.361% | 17.361% | 12.533% |  |
| [Case4-linear](Case4-linear/holdout/report.json) | 6/6 | 11.093% | 11.093% | 7.753% |  |
| [Case1-fan](Case1-fan/holdout/report.json) | 3/5 | 0.000% | 0.000% | 0.000% | LINE_SEARCH_UNRESOLVED |
| [Case2-fan](Case2-fan/holdout/report.json) | 2/5 | 0.000% | 0.000% | 0.000% | LINE_SEARCH_UNRESOLVED |
| [Case3-fan](Case3-fan/holdout/report.json) | 4/5 | 0.000% | 0.000% | 0.000% | LINE_SEARCH_UNRESOLVED |
| [Case4-fan](Case4-fan/holdout/report.json) | 3/6 | 0.000% | 0.000% | 0.000% | LINE_SEARCH_UNRESOLVED |
| [Case1-fan-active](Case1-fan-active/holdout/report.json) | 3/5 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |
| [Case2-fan-active](Case2-fan-active/holdout/report.json) | 2/5 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |
| [Case3-fan-active](Case3-fan-active/holdout/report.json) | 4/5 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |
| [Case4-fan-active](Case4-fan-active/holdout/report.json) | 3/6 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |
| [Case3-adaptive-extended](Case3-adaptive-extended/failure.json) | 4 | — | — | — | LINE_SEARCH_UNRESOLVED |
| [Case3-trained-linear](Case3-trained-linear/holdout/report.json) | 5/5 | 17.361% | 36.070% | 3.811% |  |
| [Case3-trained-split](Case3-trained-split/holdout/report.json) | 4/5 | 0.000% | 0.000% | 0.000% | LINE_SEARCH_UNRESOLVED |
| [Case3-trained-split-active](Case3-trained-split-active/holdout/report.json) | 4/5 | 0.000% | 0.000% | 0.000% | NONLINEAR_LIMIT |

[各段階の生データと物理残差の最大値](comparison.json)
