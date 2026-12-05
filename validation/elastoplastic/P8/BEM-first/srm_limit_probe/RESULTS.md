# Case1〜4 の限界追跡と独立点再生

PR #16 の基準は `3265a6f`。元の材料、c/F、atan(tanφ/F)、ψ=0、境界・構成・局所残差1e-8、合力1e-7を使用した。表中の F は保存済みの離散釣合い点。全ケースの安全率は未確定。

## 保存済み終点での独立診断

各ケースで同じ50座標を固定し、処女状態から全保存増分を再生した。凹角基準点と同心リングの23点と、領域内 Halton の27点を分けた。正規化診断は降伏超過と独立構成再生との差の大きい方に積分誤差評価を加えたもの。降伏超過単独も別に集計した。

| Case | 保存 F | 再生増分 | 凹角・リング最大 | 領域標本RMS | 領域27点で降伏超過1%超 |
|---|---:|---:|---:|---:|---:|
| 1 | 0.845 | 16 | 87.05% | 28.59% | 19/27 |
| 2 | 1.700 | 19 | 73.87% | 22.70% | 16/27 |
| 3 | 1.216067 | 12 | 75.12% | 13.36% | 12/27 |
| 4 | 2.900 | 18 | 75.03% | 23.46% | 18/27 |

Case3 は領域標本でも診断最大50.32%、塑性ひずみ増分が上位四分位の7点すべてで複合診断が1%を超えた。この分布は凹角近傍の最大値だけでは説明できず、限界機構を確定する前に解消すべき空間上の課題となる。割合は等重みの有限標本で、面積の保証値ではない。詳細は各Caseの集計JSONに保存した。1%超の標本数は診断であり、SRM v2 の合否を単独で決めない。

Case3 の変位制御で保存された最後の2区間は、下向き変位に対する F の割線勾配が +3.328、+1.840 /m。いずれも上昇区間で、折返しを観測していない。PR #15 の F=0.946210 は144支持の履歴で通常法の停止点を調べるために指定した固定F。PR #16 の F=1.216067 は69支持の別履歴で変位制御から得た点。[PR #15 の試行結果](https://github.com/tak063495-prog/excel-2d-bem/blob/0fd4015/validation/elastoplastic/P8/BEM-first/srm_acceptance_v2/branch_trials/EXPLORATION_RESULTS.md)

## 再現

リポジトリのルートで以下を実行する。フルランの NumPy は2.3.5、SciPy は1.18.1。BLAS は1スレッドとし、ケースと刻みを別プロセスで実行した。

```sh
p=validation/elastoplastic/P8/BEM-first
c=validation/elastoplastic/P8/Case3_typed_continuation
python "$p/probe_case_corners.py" --case 3 --input "$c" --out /tmp/case3-holdout --holdout
python "$p/srm_limit_probe/holdout_summary.py" /tmp/case3-holdout "$c/input.json" /tmp/case3-summary.json
python "$p/srm_limit_probe/probe.py" "$c" /tmp/case3-displacement --mode displacement --point 4.61182336182336 10 --increment .0025 --workers 4
```
