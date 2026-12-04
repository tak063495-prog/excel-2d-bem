# P8 ベンチマーク / SRM（実装・検証中）

**P8 gate は未達。PR #12 は Draft、main へマージしない。**
円筒の増分散逸と斜面の支持点外の空間誤差は、[分割別の実測と回帰記録](../../validation/elastoplastic/P8/BEM-first/refinement/README.md)を参照。
P7、短要素の自己積分精度修正、境界ひずみマップの丸め誤差修正（PR #13）は main に反映済み。
Case1〜4 は確定済みマニフェストを使い、参照 Fs に合わせた入力変更は行わない。

## 最新の開発優先順位（ユーザー指示）

[**P8_BEM_FIRST_PLAN.md**](P8_BEM_FIRST_PLAN.md) を今後の実装順序として優先する。BEMのCase1〜4試行、P2高次塑性源・P5縮約・P6適応・P7 FMMの統合を主目的とし、FEMは参照に限定する。以下の過去の測定記録と必須gateは変更しない。

## 実装

- `benchmarks.py`: 円筒、斜面、有限閉領域の粗い帯基礎、独立な円筒 Tresca 参照解。
  境界は二次補間、支持セルは非凸多角形を完全に覆う。BC は辺ごとの定数を明示する。
- `benchmark_boundary.py`: 支持セルが外周と交わる位置を境界分割に反映し、BC を維持。
- `benchmark_problem.py`: P6 の固定行列から列を直接取り出す。6条件で従来組立と行列・履歴が一致。
- `strength_reduction.py`: c/F、atan(tan(phi)/F)、固定psi=0。重力と強度を別フレームに保存。
  全塑性状態を保持し、棄却・再開・パラメータ一時変更の復元を検証。
- `srm_monitor.py`: 独立内点を処女状態から各フレームの F・重力に従って再生。
  降伏だけでなく構成則履歴の整合も監視。有限サンプルであり連続体の厳密上界ではない。
- `srm_continuation.py`: 指定境界点の変位を制御し、F を追加未知数として平衡枝を追跡。
  受理フレームには実際の F・荷重・全材料履歴を保存。F が増加しない解は未受理の転回候補。
- `parallel_benchmark.py`: 明示指定で最大4プロセスへ評価点を分配。各点の要素和・積分・判定は同一。
  BLAS は各プロセス1。既定は1。2D行列/履歴、非零3D場、SRM監視・再開の同値性を確認。
- `slope_benchmarks.py`: 面積100+58、E比1:2、異なるc/phiを持つ追加の複数材料斜面。
  公開参照 Fs は仮定しない。元のCase1〜4とは別ケース。
- `foundation_benchmarks.py`: 有限・多角形断面の1/4円形基礎。粗滑条件を明示し、
  閉じた二次三角形境界と完全被覆tet支持を作る。実円・半無限体への収束は別のgate。
- `P8/reference/linear_tetra.py`: BEMの核・材料・組立を使わない独立P2 tet弾性参照。
  同じ有限多角形領域でパンチ縁を細分化し、独立な反力収束を測る。
- `P8/reference/slope_fem.py`: 独立P2三角形の静的SRM参照。形状・体積力・弱形式組立・
  制御方程式はBEMと別実装。局所MC積分則は検証済みP3を共用し、独立構成則とは呼ばない。
- `P8/reference/slope_history.py` / `run_slope.py`: 各受理段階を保存し、再開時は処女状態から
  全段階の局所履歴・平衡・合力を再検証。履歴指紋とコードハッシュの欠落・不一致を棄却。

細かい円筒では、単位pの係数丸め上界が1e-8を越えると全評価点が数値積分へ戻る。
`BenchmarkProblem`だけに明示的な`source_coefficient_stress_atol`を追加した（既定1e-8は不変）。
円筒の候補では1e-7を指定し、独立P2係数積分との差は最大9.0e-11 kPa。
CLIでは`--source-coefficient-stress-atol 1e-7`と明示する。省略時は保存入力の形式も従来どおり。
これは係数評価の予算であり、受理時の物理残差を緩めない。故意にR/Sを破壊した候補は
新鮮な物理証明で棄却される（構成則誤差8.7%）。

既存 Dense には内点証明の private フックのみを追加し、既定は同じ `fields()` を直接呼ぶ。
物理基準は境界・構成・局所残差1e-8、合力1e-7を維持。Newton停止も最小二乗法停止も崩壊ではない。

## 候補の測定結果（最終段階回帰ではない）

| 対象 | 結果 | 判定範囲 |
|---|---|---|
| 拘束自重柱 | 独立な応力/塑性ひずみ解、F=2/4の変位制御解に一致 | 固定セルの離散解・履歴 |
| 独立内点監視 | 弾性柱は約4.2e-13、粗い塑性柱の見逃しは最大72%を検出 | 監視手法の検証 |
| 斜面支持 h=4/2/1 | 面積158、包含・非重複・完全被覆 | 幾何 |
| Case1〜4、境界h=2 | 初回重力0.1で合力1.47e-6 | 未判定 |
| 斜面の弾性境界診断 | h=1一様4.62e-7、h=1/grading3は4.48e-8、h=.5/grading3は5.80e-9 | 後二者は合力基準内 |
| Case1/2/4、h=1/grading3、支持h=4 | 強化した初期Fで重力1まで受理 | Fs未確定 |
| Case3、支持h=4、交点整合境界h=1 | 塑性化後の合力7.59e-7→3.45e-8 | 境界分割の影響を確認 |
| 同Case3の独立内点 | 重力1で整合誤差10.69%、降伏違反7.09% | 空間gate未達 |
| Case3、支持h=2、境界h=.5 | 固定Fの経路は1.10まで、1.15のNewton/最小二乗法は未解決 | Fsの区間ではない |
| 同Case3の変位枝 | F=1.171664/1.199272/1.216067の平衡を受理、次は合力1.14e-7 | 安定性・Fs・空間収束未確定 |
| 円筒 angular8/radial4 | 応力14.22%、変位1.88%の独立解誤差 | 空間gate未達 |
| 円筒 angular16/radial8 | 応力1.88%、変位1.13% | 空間gate未達 |
| 円筒 angular16/radial16 | 応力4.28%、変位0.167%、塑性域半径0.683%、終状態の仕事指標0.0818% | 応力収束は未達・非単調、散逸総和とは区別 |
| 同円筒の増分比較 | 境界/応力/塑性履歴の相対差は最大2.69e-7 | 時間増分誤差は小さい |
| 円筒、内側4リングの半径方向3分割、384点 | 応力0.537%、変位0.247%、塑性域半径0.683%、終状態の仕事指標1.65% | 全段階の物理基準内、散逸・空間収束は未確定 |
| 円筒、半径方向9分割、768点（PR13修正後） | 応力0.536%、変位0.250%、塑性域半径0.102%、終状態の仕事指標1.699% | 全段階と増分比較の物理基準内、散逸総和の再回帰が必要 |
| 同円筒384→768点 | 応力差0.00330%、変位差0.00354%、増分変更による履歴差は最大1.27e-8 | サンプル場は安定、散逸の検証を代替しない |
| 同円筒と旧radial16の差 | 変位0.0795%、応力3.81%。増分変更による履歴差は最大3.73e-8 | 粗い解との一致だけで収束と扱わない |
| 帯基礎、支持h=2、境界h=.1交点整合 | q/cは1.65→3.83→5.59→6.92→8.13、全試行が物理基準内 | 限界plateau・機構・空間収束未達 |
| 複数材料斜面、支持h=4、境界h=.5 | 完全被覆、全重量3160、F=.4で重力1まで受理 | Fs・空間収束未確定 |
| 3D基礎の弾性境界40/160面 | 合力不釣合い0.00852/0.00267 | 1e-7 gate未達。MC荷重枝は未実行 |
| 同じ有限3D領域の独立P2 tet参照 | 縁細分化反力20.7679→20.6846 kN、差0.40%。BEM160面反力20.6240 kN | 反力差0.293%でも合力gateを代替しない |
| Case3独立P2 FEM、h=2/1/.5 | 同一最終制御変位-.236691 mでF=1.204182/1.185849/1.176038 | 細かい2メッシュ差0.834%、Fsは未確定 |
| 同一変位のBEM対FEM h=.5 | Fの差3.01%/2.46%/3.68% | BEM支持h=2の空間gate未達 |
| Case3 BEM、支持h=1、境界h=.5 | F=.7の重力.75までは受理、重力1でNewton残差約1.60e-5に停滞 | 未判定、Fs区間ではない |
| 同Case3、重力刻みを.05に縮小 | 受理済み.75から.8を受理、その後.85で残差約4.18e-6に停滞 | 旧記載「.8で停止」を保存済み受理履歴と照合して訂正。Fs未判定 |
| Case2/4独立FEM h=1 | 固定Fは1.1/2.1まで受理、その後の変位枝は未解決 | Fs・崩壊を確定しない |

円筒の粗い結果が偶然近いことを収束と扱わない。塑性域とバッファの半径・角度両方向を細分化し、
旧256点を保持した768点では塑性段階のNewton/最小二乗等が未解決だった。
残差Jacobianは方向差分と約1e-11で一致するが、これは安定性・崩壊の証明ではない。
半径方向のみを細分化した384点は最終荷重まで通過。さらに9分割した768点は、
非線形計算前の境界ひずみマップ精度で未達だった。
この失敗を7点で再現し、要素内相対座標と精度を保つ加算による修正をPR #13で回帰・レビュー後にmainへ反映。
旧失敗4点が通過し、旧合格3点はbyte一致。一様ひずみ誤差4.96e-19、別経路の場評価との差1.67e-15。
平面ひずみ/平面応力/3D×自重あり/なしの既存6条件も通過。
768点の全荷重・増分比較は凍結版ba7efd7で完了し、全物理基準を通過した。
どちらも同一の全荷重経路を処女状態から再生し、最終塑性状態の補間は行わない。
Case3の変位枝は実装済みドライバでも旧チェックポイントから再現し、試作解との差は最大2.3e-16。
独立FEMとの比較で同じ変位のFに差が残り、BEM支持h=1でも重力1の解はまだ得られていない。
独立参照の平衡枝と増分変位・全ひずみの図は
`validation/elastoplastic/P8/probes/Case3_static_comparison` に保存（塑性ひずみ図や崩壊証明ではない）。

## 回帰・レビュー

`validation/elastoplastic/P8/regression` に組立6、履歴1、内点監視3、プロセス同値4、
既存P4の2D quick10、変位枝1、複数材料入力1を保存。ゼロ荷重CLIも別途確認。
追加で係数予算2、3D基礎入力/独立アフィン参照1、独立斜面FEM組立1、
塑性化した5段階のFEM履歴再開と8種類の不正データ棄却を確認。
診断用の固定降伏面での強度解析微分は材料点12条件・独立FEM全体3条件で差分と一致（最大約8.5e-10）。
これは`reference/analytic_strength.py`内の試作FEM制御器に限定し、製品のSRM制御器は変更していない。
Case2/4の同一変位目標を再試行したが、新しい段階は0件で未判定。解析微分の一致を根の存在やFsの証明にしない。
実BEM CLIの再開でも、元の全履歴が保持されて新しい荷重1段階だけが追加されることを確認。
再開元は`parent.json`に原文で保存し、ハッシュ・実行引数・ドライバを記録する。不正なJSON型は初期化前に棄却。
終了時の再レビューで、円筒スクリプトの旧`plastic_work`が最終σ:累積εpだったことを確認。
回転する塑性流れでは増分散逸の和と一致しないため、旧結果には`work_definition_audit.json`を付し、
散逸の合格判定には使わない。各受理状態を保存し、σ_new:Δεpの和を集計するよう修正。
回転するTresca流れでは正しい総和0.010に対し終状態指標0.005となる反例を独立な乗数式で検証し、
弾性除荷の増分0、状態非変更、不整合履歴の棄却、実ゼロ荷重CLIの全フレーム保存も確認。
**修正後の大規模BEM散逸回帰は未完了**であり、P8 gateは引き続き未達。
各候補のsource SHA/ハッシュを保存する。これらは段階全体の合格宣言ではない。
初回の並列3D比較失敗は実時間 `seconds` の一致を要求したテスト誤りで、初回結果も残す。
最終比較は場がbyte単位で一致し、誤差推定・積分選択・判定も一致。実時間のみ比較対象から除外。
予備静的レビューと修正指摘は `preliminary_review.json`。P8全gate終了後に改めて全回帰・静的レビューを行う。

## 再現

リポジトリ直下、Python/NumPy/SciPy/threadpoolctl。BLAS=1。

```powershell
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_assembly.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_srm_history.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_srm_spatial.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_parallel_benchmark.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_srm_continuation.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_mixed_slope.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_coefficients.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_foundation_inputs.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_slope_reference.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_slope_checkpoint.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_history.py
.venv/Scripts/python.exe validation/elastoplastic/P8/reference/run_radial_reference.py
.venv/Scripts/python.exe validation/elastoplastic/P8/reference/run_slope.py Case3 --h 1 --strengths .8 .9 1 1.1 --displacements -.08295863853983108 -.09125450239381423 -.10037995263319566 --out validation/elastoplastic/P8/Case3_reference_example
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py Case3 --initial-strength .7 --align-supports --boundary-h .5 --support-h 2 --workers 4 --strengths .8 .9 1 1.1 --out validation/elastoplastic/P8/Case3_example
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py MixedSlope --initial-strength .4 --workers 4 --out validation/elastoplastic/P8/MixedSlope_example
```

`--resume accepted.json` は受理済みの全フレームを各Fで検証して再開する。
再開元の原文・ハッシュ・引数は結果フォルダにも残すため、最初の新規試行が失敗した場合も元の履歴を追跡できる。
`--control-region`、`--control-point x y`、`--displacements ...` で変位枝を指定する。
`--audit` は全履歴を独立内点で監視。`--audit-stop-on-violation` は最初の未達で停止し、
`complete_history_audited=false` を明示する。失敗は UNDETERMINED、Fsはnull。
探索用の試作コードは `P8/probe_scripts`、初期失敗も `P8/probes` に保存。

## 独立参照・残るgate

円筒は半径方向釣合い、st-sr=2c、平面ひずみ、塑性非圧縮性から導出する。
初期降伏p=c(1-a²/b²)、限界p=2c log(b/a)。限界以上の一意変位を仮定しない。
塑性仕事は解析ひずみを半径方向に独立積分。直線弦による幾何誤差も区別する。
導出と別の半径方向FEMによる照合は`validation/elastoplastic/P8/reference/CYLINDER_REFERENCE.md`。
独立な弱形式・メッシュと共有MC則による64/128/256要素の体積重み付き応力誤差は1.324/0.662/0.331%、
散逸誤差は0.172/0.00876/0.00254%。この軸対称単調経路では増分散逸と終状態指標の一致も確認。
これを一般のBEM経路へ仮定しない。

帯基礎は関連phi=psi=0・無重量・粗い剛体パンチ。
半無限体の目標q=(2+pi)cは [Itascaの検証問題](https://docs.itascacg.com/itasca930/flac3d/zone/test2d/VerificationProblems/PrandtlsWedge/PrandtlsWedge-2d.html) に対応。
有限閉領域の寸法・境界・支持・変位枝・機構を収束させる必要がある。
3D円形基礎は粗滑条件で参照係数が異なるため混用しない。

未完了: 円筒応力/空間収束、帯基礎の限界枝/機構/領域収束、複数材料斜面の収束、
Case1〜4のSRM・機構・独立静的比較、3D円形基礎・混在のP8検証、凍結版の全回帰と終了時レビュー。
必須gateが未達の間はP8をマージせず、P9以降に進まない。

## 2026-12-04 BEM優先の継続実装

[BEM-firstの入力・全結果・解釈](../../validation/elastoplastic/P8/BEM-first/README.md) に分離保存した。元の失敗・履歴は変更しない。

Case1/2/4の受理済み自重履歴を再認証し、実際にSRMを試行した。支持h=4、交点整合境界h=.5では、最後の平衡根Fは0.845/1.70/2.90、次の0.87/1.75/3.00が線探索または合力で未解決。空間精度・安定性・Fsの合格を意味しない。

P1/P2の独立材料状態から固有応力係数を作り、P2源積分、P5のQ/R・接線へ結合する固定三角形版を実装した。単に源の積分次数を変えたものではない。全連成/縮約・行列フリー・平面両状態・異材界面の8条件、非一様塑性の既知解5条件（P0未達の検出を含む）、SRM全履歴の独立内点・例外時復元2条件、P0四辺形/P2三角形の混在を検証した。既存P2の40条件、P0組立6条件・空間監視3条件・並列4条件・仕事履歴も回帰した。これらはP8全体の凍結回帰ではない。

CLIでは `--plastic-degree 1|2 --triangulate-supports --workers 1` を明示する。これは新規virgin三角形分割で、既存の塑性履歴を移送しない。ネイティブ四辺形/3Dの高次状態、hp適応、FMM統合、斜面の空間・増分・限界機構は未完了。独立監視には一般のP2源を使い、P0専用評価で代用しない。

全Caseの実際のBEM変形・塑性ひずみ・最大工学せん断・F–変位曲線は `BEM-first/figures_latest`。表示倍率10、ひずみ色域を共通化し、入力/状態署名を検証する。未受理点の変位・Fsを推定して図へ補わない。
