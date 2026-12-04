# P8 ベンチマーク / SRM（実装・検証中）

**P8 gate は未達。PR #12 は Draft、main へマージしない。**
P7 と短要素の自己積分精度修正は既に main に反映済み。
Case1〜4 は確定済みマニフェストを使い、参照 Fs に合わせた入力変更は行わない。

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
| 円筒 angular16/radial16 | 応力4.28%、変位0.167%、塑性域半径0.683%、塑性仕事0.0818% | 応力収束は未達・非単調 |
| 同円筒の増分比較 | 境界/応力/塑性履歴の相対差は最大2.69e-7 | 時間増分誤差は小さい |
| 帯基礎、支持h=2、境界h=.1交点整合 | q/cは1.65→3.83→5.59→6.92→8.13、全試行が物理基準内 | 限界plateau・機構・空間収束未達 |
| 複数材料斜面 | 完全被覆、全重量3160、93組の界面点整合 | 入力検証、平衡は別測定 |

円筒の粗い結果が偶然近いことを収束と扱わない。塑性域とバッファの半径・角度両方向を細分化し、
旧256点を保持した768点で同一の全荷重経路を処女状態から再生中。最終塑性状態の補間は行わない。
Case3の変位枝は実装済みドライバでも旧チェックポイントから再現し、試作解との差は最大2.3e-16。

## 回帰・レビュー

`validation/elastoplastic/P8/regression` に組立6、履歴1、内点監視3、プロセス同値4、
既存P4の2D quick10、変位枝1、複数材料入力1を保存。ゼロ荷重CLIも別途確認。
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
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py Case3 --initial-strength .7 --align-supports --boundary-h .5 --support-h 2 --workers 4 --strengths .8 .9 1 1.1 --out validation/elastoplastic/P8/Case3_example
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py MixedSlope --initial-strength .4 --workers 4 --out validation/elastoplastic/P8/MixedSlope_example
```

`--resume accepted.json` は受理済みの全フレームを各Fで検証して再開する。
`--control-region`、`--control-point x y`、`--displacements ...` で変位枝を指定する。
`--audit` は全履歴を独立内点で監視。`--audit-stop-on-violation` は最初の未達で停止し、
`complete_history_audited=false` を明示する。失敗は UNDETERMINED、Fsはnull。
探索用の試作コードは `P8/probe_scripts`、初期失敗も `P8/probes` に保存。

## 独立参照・残るgate

円筒は半径方向釣合い、st-sr=2c、平面ひずみ、塑性非圧縮性から導出する。
初期降伏p=c(1-a²/b²)、限界p=2c log(b/a)。限界以上の一意変位を仮定しない。
塑性仕事は解析ひずみを半径方向に独立積分。直線弦による幾何誤差も区別する。

帯基礎は関連phi=psi=0・無重量・粗い剛体パンチ。
半無限体の目標q=(2+pi)cは [Itascaの検証問題](https://docs.itascacg.com/itasca930/flac3d/zone/test2d/VerificationProblems/PrandtlsWedge/PrandtlsWedge-2d.html) に対応。
有限閉領域の寸法・境界・支持・変位枝・機構を収束させる必要がある。
3D円形基礎は粗滑条件で参照係数が異なるため混用しない。

未完了: 円筒応力/空間収束、帯基礎の限界枝/機構/領域収束、複数材料斜面の収束、
Case1〜4のSRM・機構・独立静的比較、3D円形基礎・混在のP8検証、凍結版の全回帰と終了時レビュー。
必須gateが未達の間はP8をマージせず、P9以降に進まない。
