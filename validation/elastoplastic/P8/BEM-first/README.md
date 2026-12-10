# P8 BEM優先の実装・検証記録

円筒の累積散逸、斜面の独立50点での比較、境界ひずみ写像の修正後回帰は[細分試験の記録](refinement/README.md)にまとめた。

PR #12 の [改訂計画](../../../../docs/elastoplastic_bem/P8_BEM_FIRST_PLAN.md) に従う。P8全体は未達。Draftを維持し、mainマージ・P9移行を行わない。Fsは全Caseで未確定。旧記録は保存し、今回の結果はこのディレクトリに分離した。

## B0/B1：実際のBEM SRM試行

Case1/2/4の既存の自重100%受理履歴を再認証してから強度低減を試行した。境界分割を変更した試験は、塑性履歴を移植せず、virgin状態から同じ自重経路を再生した。支持h=4 m、材料・幾何・物理gateは共通。

| Case | 元の境界での最終受理F → 次の未解決F | 支持と整合した境界h=1 | 整合境界h=0.5 |
|---|---|---|---|
| 1 | 0.4 → 0.5、合力未達 | 0.72 → 0.745、合力未達 | 0.845 → 0.87、線探索未解決 |
| 2 | 1.1 → 1.2、合力未達 | 1.45 → 1.5、合力未達 | 1.70 → 1.75、合力未達 |
| 4 | 1.8 → 2.0、合力未達 | 2.50 → 2.60、合力未達 | 2.90 → 3.00、合力未達 |

これらは離散平衡根であり、安定性・空間精度・最終Fs・Fsの区間を示さない。粗い支持のまま境界を細かくして大きいFが受理されたことを、斜面安定性の改善や精度合格と解釈しない。

### 独立内点で確認した空間未達

凹角近傍に幾何から固定した3点 `(15.93,3.91), (16.07,3.91), (15.93,4.03)` を置き、各点をvirginから実際の受理経路に沿って再生した。`B1/Case*_corner_witness` の最大監視指標はCase1〜4順に11.383%、9.134%、12.533%、7.753%で、既定1%を超えた。Case1/2/3は初期Fの自重1、Case4は自重1後のF=1.2で検出した。点を選んだ監視なので、違反がないことから全領域の合格を推定するものではない。

`B1/corner_P2_crosscheck` で同じ全点履歴を一般のP2源積分に置き換えて再計算し、全4ケースで違反を再現した。解析P0源との最大応力相対差は7.86e-17。今回の点では源積分の相違が空間未達を説明しない。

`B1/Case*_offnode_audit` の高密度走査は、先に保存全フレームを物理再認証（Case1/2/4それぞれ17/20/19フレーム）した。全点監視は自重.5/.25/.5まで進んだが、別の独立点で未達が確定したため残りを停止した。元の入力・受理履歴、停止理由、途中ログ、プロセス測定値を保存した。未保存の途中場の最大指標を捏造せず、全点・全経路の完了や合格には数えない。

`B0/Case{1,2,4}` は最初の診断記録コードにあった `abs(list)` のTypeErrorで停止した試験。BEMの求解失敗ではない。該当コードは `archive/run_case_baselines_initial.py` に保存し、修正後の `B0/Case*_v2` を数値基準とする。

### Case3の停止点訂正

既存の `../Case3_h05_support1_small_gravity/accepted.json` は自重0.80まで受理している。次の0.85が線探索未解決だった。以前の文書・PR説明にある「0.80が未解決」は実データと一致せず、この照合結果で訂正する。支持h=1、F=0.7である。

`B1/Case3_linearization` は同じ旧0.75親から0.80への再試験で、直接Dense・P5縮約とも3反復で物理gateを満たした。新たな0.80の到達改善を意味しない。接線の方向差分は一致した。ただし収束後の微小なNewton補正を比較した相対差0.865は丸め域の比であり、接線不一致の根拠にはしない。実際の停止点0.80→0.85は別の `B1/Case3_actual_stop085` で診断し、最初のNewton点で補正の絶対量と相対差を比較する。

## B2：実際の高次塑性状態とBEM積分の結合

実装コミット：`fbb33b66bc946ef00cd4b4084ff4a93cd56e49a2`。

- 固定三角形ごとにP1は3点、P2は6点の独立なMC状態を持つ。点は全て支持内部、重みは正。P1/P2の積分則は次数2/4までのモーメントを再現する。
- 無次元の局所アフィン座標で完全多項式を補間し、物理座標のP2固有応力係数へ変換する。Vandermonde条件数はP1約6、P2約45.43。幾何の条件数も別途保存する。
- 各点の塑性ひずみから `p=C:epsilon_p` を作る。係数写像をQ/Rに含め、P5の残差・全連成/縮約接線にも含めた。構成残差を平均して隠さない。閉じた物理支持と複数の状態点を区別する。
- 独立内点では一般のP2源積分を使い、各点の履歴をvirginから全受理フレームに沿って再生する。SRMでは各フレーム自身のFを使う。支持次数0用の高速評価へ誤って流さない。
- 近傍の変位源積分は高次結合に限り細分化上限8を明示する。元の既定値6、許容誤差、連続2回の精度確認を維持する。最初の未達と追加積分後の結果を両方保存する。

`B2/regression` は平面ひずみ/平面応力×P1/P2の非線形根、直接Dense対縮約、Jv差分、Schur補正、再開、行列フリー比較、異材界面の試験。`B2/nonuniform_fields` は同じ2三角形で線形塑性ひずみ・一様降伏応力となる適合変位の既知解を比較し、回転した場と独立内点も検証する。P0は合力不釣合い0.00186で未達、P1/P2は物理gateと独立点を満たす。これは製造解の結果で、円筒・斜面の精度合格ではない。

CLIは `run_benchmark.py --plastic-degree 1|2 --triangulate-supports --workers 1` を明示して使う。四辺形の入力を2つの三角形へ分割する操作は新規virgin解析用で、既存の塑性履歴を移送しない。ネイティブ四辺形の高次状態、3D高次状態、h/p変更時の履歴再生、FMM統合、次数制限は未実装。通常のP0経路は変更しない。

## 円筒・図・判定

修正した増分散逸の768点全履歴再計算は `B0/cylinder_incremental_dissipation`。全4増分と大きい増分への変更が物理gateを満たした。各受理フレームと `sigma_new:delta_epsilon_p` の累積を保存し、散逸0.0007619218255、独立参照0.0007750880588、誤差1.699%で1%目標未達。荷重刻み変更による散逸差7.11e-15。この経路では終状態指標と一致したが、一般の経路には仮定しない。応力誤差0.536%、変位0.250%、塑性域半径0.102%だけで円筒全gateを合格にしない。

P0/P1/P2の同一境界比較は `B2/cylinder_same_boundary_p*`。angular4/radial2、境界h=.1の全3次数は同じ弾性段階の合力不釣合い1.69945e-6で1e-7を超えた。物理支持16個、状態点16/48/96。並行するWindows単発実行の総時間は24.6/489.7/984.5秒で、高次積分は未最適化。ピークRSSと専有環境3反復は未測定で、同精度の速度比較ではない。塑性次数の効果と区別して境界側の未達を先に解消する必要がある。未達状態から応答・散逸精度や速度優位を主張しない。

`figures` は元の境界との比較、`figures_latest` は全Caseの実際の受理済みBEMデータから作った変形（表示倍率10）、塑性ひずみ、最大工学せん断塑性ひずみ、支持分割、F–制御変位曲線。`figures_states` は最終増分を再生した実際のMC分岐と、別フレームの独立点誤差をそれぞれのF・自重係数を明記して表示する。塑性ひずみxyはテンソル成分、最大工学せん断は3D主塑性ひずみの最大差、単位は無次元。色域は同じ図群で共通。変位最大値は境界節点・内点サンプルの最大で、連続体の最大値ではない。未受理点を補間して図を作らない。

境界・構成・局所1e-8、合力1e-7、独立監視の既定1%を維持する。ここでの小規模回帰合格・有限内点監視・離散平衡根はP8全gateの合格ではない。

Case3の実停止点0.80→0.85は直接Dense・P5縮約の両方で残差約4.17513e-6、線探索未解決を再現した。最初のNewton点で補正の相対差3.55e-13、絶対差1.04e-15、条件数約719。方向差分も一致し、この試験では縮約処理が停止原因である証拠はない。非線形枝の存在・安定性・崩壊を結論しない。

## 回帰と再静的レビュー

集約は `results.json`、回帰後の対象範囲の再レビューは `post_regression_static_review.json`。数値モジュール6ファイルが実装コミットから変わっていないことと、テスト記録のソースハッシュを確認した。CLIの表示では物理支持数と状態点数を分け、高次の活動支持数を点数と混同しないよう修正し、近似基底・点・重み・条件数も別ファイルへ保存する。この追補差分は出力メタデータのみで、コンパイル・CLI読込を確認した。変更した支持範囲内で未解決のコード指摘はないが、P8終了時の全回帰・Linux検証・最終リリースレビューではない。

回帰を再実行する場合、旧結果を上書きしないよう環境変数 `P8_OUTPUT` を新規の出力先に設定する。仕事履歴試験もこの変数へ対応し、元の既定保存先は維持した。高次試験は `P8_POLY_OUTPUT` / `P8_POLY_FIELDS_OUTPUT` / `P8_POLY_SRM_OUTPUT` を個別に指定できる。P2既存40条件のドライバーは `verify_plastic_integrals` をimportして `OUT` を新規先へ差し替えて実行した。

```powershell
$env:P8_OUTPUT='validation/elastoplastic/P8/BEM-first/B2/p0_regression'
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_assembly.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_srm_spatial.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_parallel_benchmark.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_history.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_polynomial_coupling.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_polynomial_fields.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_polynomial_srm.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_polynomial_mixed_degree.py
.venv/Scripts/python.exe validation/elastoplastic/P8/BEM-first/probe_case_corners.py
.venv/Scripts/python.exe validation/elastoplastic/P8/BEM-first/verify_corner_witnesses.py
.venv/Scripts/python.exe validation/elastoplastic/P8/BEM-first/collect_results.py
```
