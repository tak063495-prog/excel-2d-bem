# P8-S Case3 初回検証

選点型BEM、Exact MC、ψ=0、H=0、元の物理受理基準を使用した。Case3の境界450要素、材料、形状、境界条件、積分設定を固定した。比較元の履歴と独立点は PR16 の Case3 切り分けから取得した。[元の比較と生成手順](https://github.com/tak063495-prog/excel-2d-bem/blob/9507f0750f857eec8f7f611ed6bd752106b02716/validation/elastoplastic/P8/BEM-first/srm_limit_probe/CASE3_ISOLATION.md)

## S0 塑性源作用とひずみ写像

69支持の固定履歴 F=1.10 の受理状態で、保存塑性源による境界変位作用 Q、内点ひずみ作用 R、境界解と自重によるひずみ L を選点で別々に直接評価した。組立済み作用との差は相対L2で順に 3.90e-16、1.15e-15、1.59e-15。Q/Rは同じ解析積分の原始式を共有する。この照合は対象状態の作用と選点に限られる。[数値記録](S0/frozen_actions.json)

## S1 同じ状態点数での支持配置

各元支持の設計点4点で、F=0.70・自重100%の複合残差を計測した。面積に残差二乗平均を掛けたスコアの上位8支持を四分割した。面積上位8支持を同様に分割したものを対照とした。両案とも処女状態から同じ増分を再生した。評価には設計点と新しい選点から独立した固定50座標を用い、表のRMSは領域内27点で計算した。最大値は凹角付近23点を含む。

| P0支持の案 | 点数 | F=0.70 自重100% RMS | 同段階の最大値 | 厳密受理の上端 | 最初の固定F棄却 |
|---|---:|---:|---:|---:|---|
| 元の支持 | 69 | 1.4303% | 17.3593% | 1.10 | 比較系列を完走 |
| 全支持を二分 | 138 | 1.3432% | 17.3051% | 1.00 | F=1.10 反復上限 |
| 面積上位を四分割 | 93 | 1.4493% | 17.5804% | 0.70 | F=0.80 直線探索停止 |
| 設計残差上位を四分割 | 93 | 1.3598% | 17.2183% | 0.70 | F=0.80 直線探索停止 |

自重終了時の独立領域RMSは、設計残差で選ぶと同数の面積対照より6.18%低下した。直線探索停止時の残差は面積案3.60e-6、設計残差案約1.06e-4で、固定強度履歴での採用根拠は得られていない。既定の固定Fソルバーでの採用は見送る。RMSと最大値は独立点の場の指標であり、Fs の5%基準は限界状態の認証後に別途評価する。[全比較](S1/marking_comparison.json)

## S3 擬似弧長継続

低減方程式に、無次元化した塑性源と F の割線に直交する条件を追加した。収束点は固定親履歴から元のExact MC残差と物理基準で再認証する。減少する F の候補は単調増加を前提とする既存履歴へ書き込まず、別の候補記録へ保存できる。折返しを持つ製造問題を通過し、拘束柱の独立解との差は変位2.53e-15 m、応力7.09e-13 kPaだった。擬似弧長法の使用と物理認証の要件は分かれる。[回帰結果](S3/arc_regression.json) [擬似弧長法の定式化](https://ipsen.math.ncsu.edu/ps/sinum65438.pdf)

450境界要素・138支持のCase3で F=1.000000 の同じ認証済み親履歴から比較した。擬似弧長法は6反復で F=1.0740801419 に達し、元の物理基準を通過した。合力残差は1.47e-8。同じ F を指定した固定F法は直線探索が停止し、最後の残差は5.62e-5だった。[同一親・同一Fの比較](S3/case3_arc_comparison.json)

擬似弧長解の履歴を独立50点で再生したところ、領域27点のRMSは4.133%、全50点の最大は63.20%、領域27点のうち20点で1%を超えた。この F は離散平衡点として記録する。連続場の限界状態、分割収束、Fs の5%基準は未認証。[独立点の評価](S3/case3_arc_holdout.json)

93支持の設計残差案にも、PR15の6面相補条件を固定Fの再試行として適用した。停止時と同じ F=0.70 の自重完了履歴を親に、同じ F=0.80 で31回の残差評価で離散平衡解を受理した。元のExact MC残差は8.76e-16、合力残差は6.99e-9だった。[相補条件による再試行](S3/case3_complementarity_retry.json)

F=0.80 の独立点再生では、領域RMSは1.714%、全50点の最大は30.81%、領域27点のうち10点で1%を超えた。比較元69支持と全支持二分138支持の同じ F の領域RMSはそれぞれ2.067%、2.785%。[独立点の評価](S3/case3_complementarity_holdout.json)

## 再現

PR16の手順から `boundary` と `both` および両方の `_holdout` を作る。下のコマンドはリポジトリのルートから実行する。Pythonには既存BEM検証に使う NumPy、SciPy、Matplotlib、threadpoolctl が必要。

```sh
p=validation/elastoplastic/P8/BEM-first
q="$p/collocation_goal_adaptivity"
base=/tmp/case3-isolation
out=/tmp/p8-s-case3
mkdir -p "$out/design_input"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
cp "$base/boundary/input.json" "$out/design_input/"
python - "$base/boundary" "$out/design_input" <<'PY'
import json
from pathlib import Path
import sys

sys.path.insert(0, "source/elastic_bem_unified")
from elasticbem.elastoplastic import CoupledState, PlasticState
from elasticbem.strength_reduction import SRMFrame, SRMState

source, destination = map(Path, sys.argv[1:])
state = json.loads((source/"accepted.json").read_text())
frames = []
for frame in state["frames"][:6]:
    raw = frame["coupled"]
    coupled = CoupledState(raw["signature"], raw["boundary_unknown"],
                           tuple(PlasticState.from_dict(s) for s in raw["plastic_states"]),
                           tuple(raw["factors"]))
    assert coupled.fingerprint() == raw["fingerprint"]
    frames.append(SRMFrame(frame["strength_factor"], frame["kind"], coupled))
history = SRMState(state["signature"], tuple(frames))
(destination/"accepted.json").write_text(json.dumps(history.to_dict()))
PY
python "$p/probe_case_corners.py" --case 3 --input "$out/design_input" \
  --out "$out/design" --support-samples training
for arm in area residual; do
  python "$q/S1/replay_marked.py" "$arm" "$base/boundary" "$out/design" \
    "$q/S1/case3_holdout.json" "$out/$arm"
  python "$p/probe_case_corners.py" --case 3 --input "$out/$arm" \
    --out "$out/${arm}_holdout" --frozen-points "$q/S1/case3_holdout.json"
done
python "$q/S1/compare_marked.py" "$out/comparison.json" \
  --variant baseline "$base/boundary" "$base/boundary_holdout" \
  --variant uniform "$base/both" "$base/both_holdout" \
  --variant area "$out/area" "$out/area_holdout" \
  --variant residual "$out/residual" "$out/residual_holdout"
python "$q/S0/frozen_actions.py" "$base/boundary" "$out/frozen_actions.json"
python "$q/S3/verify_arc.py" "$out/arc_regression.json"
python "$q/S3/probe_case3_arc.py" "$base/both" "$out/arc_case3"
cp "$base/both/input.json" "$out/arc_case3/"
python "$p/probe_case_corners.py" --case 3 --input "$out/arc_case3" \
  --out "$out/arc_case3_holdout" --frozen-points "$q/S1/case3_holdout.json"
python "$q/S3/retry_case3_complementarity.py" "$out/residual" "$out/retry_residual"
cp "$out/residual/input.json" "$out/retry_residual/"
python "$p/probe_case_corners.py" --case 3 --input "$out/retry_residual" \
  --out "$out/retry_residual_holdout" --frozen-points "$q/S1/case3_holdout.json"
```

[Case3の折返し候補と5%判定](S3/CASE3_TURN.md)

## Case1・2・4の折返し探索

PR16の各Caseの追加受理履歴を復元し、41支持で擬似弧長継続した。初期刻み0.04、受理後は1.5倍（最大0.08）、棄却時は半減し次の刻みが0.0001未満で停止した。

| Case | 開始F | 最後の受理F | 上昇増分数 | 最終棄却時の相対合力残差 |
|---|---:|---:|---:|---:|
| [Case1](S3/case1.json) | 0.845625 | 0.846115 | 4 | 1.000125e-07 |
| [Case2](S3/case2.json) | 1.725000 | 1.741412 | 4 | 1.000059e-07 |
| [Case4](S3/case4.json) | 2.925000 | 2.985262 | 7 | 1.000170e-07 |

3例とも全受理点でFが上昇し、相対合力残差の基準1e-7で先の増分が棄却された。試した経路で下降点が得られず、折返し候補Fsは未確定。再現には S3/probe_other_cases.py に各CaseのPR16追加チェックポイントのディレクトリと出力JSONパスを指定する。
