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

## Case3 の保存終点からの継続

13フレームを物理残差で再認証し、保存済みの制御点でさらに下向き2.5 mmを与えた。F=1.216066827から **F=1.218428084** に進み、境界残差2.35e-16、構成残差1.97e-14、合力残差9.64e-8で受理した。下向き変位に対する割線勾配は約 +0.945 /m。この離散枝と刻みでは、元のF=1.216067より先にも上昇区間がある。

さらに下向き2.5 mmの試行は合力残差1.037e-7で棄却した。受理済み履歴は保持した。受理点F=1.218428の独立点再生でも、領域27点中11点で正規化降伏超過が1%を上回り、領域の複合診断RMSは14.41%。離散化を超えた限界機構と安全率の確認は引き続き必要。[変位制御の試行ログ](case3_displacement_2p5mm.json) · [新受理点の独立診断](holdout3_1218428_summary.json)

固定親接線の診断式は、独立な拘束柱解の強度−変位微分と照合した。終点だけを再認証する探索オプションは、全フレームの指紋・経路を照合したうえで最後の2フレームに新しい物理認証を行う。全フレーム再認証が既定。拘束柱では両復元方法の指紋が一致し、破損履歴3種を拒否した。[独立接線回帰](tangent_column_regression.json)

## 再現

リポジトリのルートで以下を実行する。フルランの NumPy は2.3.5、SciPy は1.18.1。BLAS は1スレッドとし、ケースと刻みを別プロセスで実行した。

```sh
p=validation/elastoplastic/P8/BEM-first
c=validation/elastoplastic/P8/Case3_typed_continuation
python "$p/probe_case_corners.py" --case 3 --input "$c" --out /tmp/case3-holdout --holdout
python "$p/srm_limit_probe/holdout_summary.py" /tmp/case3-holdout "$c/input.json" /tmp/case3-summary.json
python "$p/srm_limit_probe/probe.py" "$c" /tmp/case3-displacement --mode displacement --point 4.61182336182336 10 --increment .0025 --workers 4
python "$p/srm_limit_probe/assemble_checkpoint.py" "$c/accepted.json" /tmp/case3-1218428-accepted.json
```
