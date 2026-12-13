# EXSSAS多層地盤のBEM安全率推定

元Excelのマクロを実行・転載せず、12層などの多層入力を読み取る入口。元ブックを保存せず、材料・γt/γsat・γw・部分水位・上載荷重・探索条件を区別してJSONへ残す。保存済みのFsは解析入力に使わない。

## 地盤全体の弾塑性経路

`run_plastic.py`は切断面を仮定せず、全ての材料境界を結合し、地盤内部の固定塑性セルと境界積分を連成する。2D平面ひずみ・指定水圧・微小変形を対象とする追加のPython経路であり、従来のVBA弾性ソルバーとは区別する。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
python tools/exssas/run_plastic.py EXSSAS_input.xlsm --out continuum_trial --fs 1.15 --spacing 3 --cell-area 40 --cohesionless-cell-area 2 --surface-layer 5 --surface-depth .1 --surface-area .005 --max-unknowns 8000 --memory-mb 4096 --global-interval
python tools/exssas/audit_plastic.py continuum_trial --out continuum_spatial_audit.json
```

強度低減はc/F、atan(tanφ/F)とし、directのψもatan(tanψ/F)へ変換する。自重・指定水圧・上載荷重は低減しない。自重・水圧を0～1で載荷し、続く1～2で上載荷重を追加する。既定のせん断流れはψ=0°。ψ=0かつc=0の引張頂点に限り、ゼロ引張の関連頂点流れを明示的に追加する。この補完を純粋な体積不変MCの直接解とは呼ばない。旧MC則と未対応の連成経路の既定動作は変更しない。

既知体積力を解析的な多角形境界積分で評価し、別の適応積分と照合する。塑性源も閉形式だけに依存せず、独立したP2積分、必要時に高精度の弱特異積分と比較する。応力写像の失敗時だけ50桁のGauss積分を使う。許容値を緩めず、2回連続の改善・評価点数・メモリ予算を守る。線形／構成則／合力／モーメントの元の残差が通過した状態だけを保存する。

非線形刻みが解けない場合は、受理済み状態を保持したまま刻みを二分する。数値回復の予算切れは`UNRESOLVED_*`とし、Fs=0や物理破壊を割り当てない。`--resume prior/result.json`は完全なモデル署名・状態チェックサム・独立な物理残差を再検査する。

`--global-interval`は、収束した試行Fsが乾燥c=0自由面から得る解析上限に0.005以内まで近づいた場合だけ、`safety_factor_estimate`と区間を出力する。例えば1.15と1.154885705の間の中点は1.152442853。ただし下端は厳密な下界ではなく、`qualified=false`を明示し、確定した最小値を意味する`global_safety_factor`には値を入れない。上端は非収束試行でも破壊試行でもない。

`audit_plastic.py`は保存状態を別に組み立て直し、セル中心に加えて各セルの内部の別の点を評価する。中心の収束だけではセル間のMC強度超過が残ることがある。`maximum_normalized_yield_excess`、面積重み付き超過、元のコロケーション残差と、境界・塑性セル・表層帯を変えた結果を比較してから採用する。積分精度の合格を空間精度の証明に置き換えない。

比較用の`--flow davis`は、元のψ=0をDavisの関連流れへ換算する近似。まず元のc・tanφをFsで低減し、そのφに対してβ=cosφ、c*=βc、φ*=atan(βtanφ)、ψ*=φ*を適用する。直接の非関連流れとは別のモデルであり、入力ψを隠れて置き換える既定動作ではない。解析上限にもDavis用の式を使い、`flow_model`を結果へ記録する。

## 解析ツールを使う

[ブックと入力例の ZIP](https://github.com/tak063495-prog/excel-2d-bem/raw/refs/heads/main/outputs/Elastic_BEM_Python.zip) と [初回の準備](start_excel.md) を参照してください。展開版ではトップフォルダの「はじめに.md」に準備手順があります。

拡張ブックを開き、「解析ツール」の「Python を選択」で依存パッケージを導入済みの python.exe を選びます。標準版のVBAだけを使う場合は、この手順は不要です。ブックと同じフォルダに `tools/exssas`、`source/elastic_bem_unified` と `outputs/bem_vba_stage3/example/model.json` を置いてください。

「解析の種類」を選び、「解析を実行」後に「結果を更新」を押します。最初は2つのJSON入力欄を空にして同梱例を計算できます。独自のファイルを使うときは、次の見本と同じ構成のJSONを選びます。「例に戻す」は選択した2つのパスをクリアします。標準版の入力を引き継ぐ場合は、対応する解析で「JSON・CSV出力」の model.json を指定します。

| 解析 | 解析条件の見本 | モデルの見本 | グラフ |
|---|---|---|---|
| 基礎と地盤の BEM 連成 | footing_example.json | 空欄 | 基礎底面の沈下分布 |
| 荷重組合せ | loads_example.json | model.json | ケース別の境界最大変位量 |
| 多層地盤の施工段階 | ground_example.json | 空欄 | 施工段階別の地表変位 |
| シェルと地盤 | plate_example.json | 空欄 | 節点別の鉛直変位 |
| 圧密と排水 | biot_example.json | 空欄 | 地表最大沈下の時間変化 |
| 非定常浸透 | transient_example.json | model.json | 最低水頭の時間変化 |
| 自由水面 | unconfined_example.json | 空欄 | 最低水頭の時間変化 |
| すべり面の探索 | search_example.json | slope_example.json | 有効な試行面ごとの安全率 |

基礎の例の `analysis` は `compare` で、構造体・地盤を両方ともBEMで解いた結果と、梁と地盤の連成解を表示します。`bem_footing` でBEMのみを実行できます。反力の釣合いに加えて、釣合い補正前の選点残差と分割依存性も確認してください。すべり面の探索は指定候補のBishop・Janbu法による比較です。全体の強度低減については弾塑性解析と空間検査を別途実行してください。

入力は実行ごとに新しい results サブフォルダへ複製します。更新時にSHA-256を照合し、Excelの入力や外部ファイルが変わったときは過去の結果を消します。詳細な数値は result.json に残ります。グラフは最大201点です。実行エラー時は launcher_error.txt を確認してください。PDFには入力パスが表示されるため、共有前に確認してください。

Excelを使わずに同じ基礎の例を計算するコマンドは `python tools/exssas/excel_analysis.py footing --out results/footing_01` です。条件の変更には `--input`、モデルの指定には `--model` を使います。Windows で拡張ブックの全8例を再検証するには、ビルド後に `python tools/exssas/verify_excel_analysis.py build_exssas/Elastic_BEM_EXSSAS.xlsm` を実行します。この検証ではブックと同梱データの一時コピーを使用します。

## Excelからの起動

配布用の ZIP を再作成するには、試行を含めずにビルド後、リポジトリのルートから `python tools/exssas/package_excel.py build_exssas release.zip` を実行します。出力先には未使用のファイル名を指定してください。

起動したPythonのプロセスIDと結果フォルダを照合し、実行中の二重起動を防止します。異常終了後に「結果を更新」を押すと、結果未生成を表示して再計算できます。収束結果の更新時にはWindowsの暗号APIで元ブックのSHA-256を再計算します。同名の別ファイルや照合失敗時は値を表示しません。移動した同梱保存試行で原本がないときだけ「元入力未照合」と明記して履歴を表示します。

`tools/exssas/build_excel.py --source outputs/bem_vba_stage3/Elastic_BEM_VBA_Full.xlsm --out build_exssas`で、元ブックを変更せず追加シート付きのコピーを作れる。構築時だけWindows Excel・pywin32・oletoolsとVBAプロジェクトへのアクセス許可が必要。出力ブックと同じフォルダへ`tools/exssas`と`source/elastic_bem_unified`を置き、requirementsを導入する。

「EXSSAS安全率」C5で`direct`/`davis`を選び、C6に元入力、C7にPython実行ファイルを指定して「安全率を計算」を押す。バックグラウンド計算中もExcelを使用でき、「結果を更新」で推定値とその扱いを読み込む。入力変更時は古い推定値を無効化する。詳細・未解決の理由・元入力ハッシュは結果フォルダへ残す。元ブックのマクロは起動しない。

D10の推定幅は区間表示の条件であり、力・材料・非線形残差の許容値を変更しない。CLIでは`--interval-tolerance`で指定でき、既定値は0.005。例えばFs=0.99を全荷重で解けたDavis試行に幅0.015を指定した場合、0.99～約1.000214を表示できる。未収束試行には適用しない。幅を広げて表示した結果を、既定の精度を満たした結果として扱わない。

`--trial completed_trial`付きでブックを構築すると、保存済みの全荷重試行を同梱し、起動直後から結果を表示する。元試行の結果ハッシュと区間表示の後処理を記録する。ブックと`calculated_trial`・`tools`・`source`をまとめて移動すれば、結果の再表示と再計算ができる。入力や流れ則・推定幅の変更は、表示済みの値を無効化する。不正な数値・未完了状態に混入した安全率・幅の不一致は読込エラーにする。既存フォルダへの起動では古い結果を上書きせず、新規出力の要約は一時ファイルから置き換える。

表層の細分化は任意です。C15の初期値0では無効です。正の面積を入力するとD13の材料番号、D15の深さ[m]が使われます。対象が複数材料の保存試行は、条件の再現にCLIを使用してください。`run_srm.py` でも材料5を既定で選択しません。従来の設定は `--surface-layer 5 --surface-depth .1 --surface-area .005` で指定できます。

乾燥した無粘着の表層に対する強度上限の判定では、水位線と地表が重なる区間を調べ、両端の片側極限のどちらかで地表に到達する場合は候補から外します。水位線の範囲外は従来のEXSSAS入力規約に従い水圧0です。対象の表層がない場合はこの方法による安全率を確定できません。

## 継続計算と剛性の感度確認

`run_srm.py`は実験的な連続強度低減の入口。既定では全荷重で受理したFs=1の状態から、荷重・支持・E・νを保持してc・φだけを低減する。共有するのは弾性行列であり、移した履歴を新強度で受理済みとはみなさない。新しい非線形試行と独立な物理残差を通った状態だけを採用する。実地盤の細分化ケースは数値停滞が残っており、最小Fsの確定済み経路とはしない。

`--start-fs`は初期載荷の強度を明示する。1未満なら強度を増した状態での載荷であり、元の強度での静的解析とは呼ばない。`--baseline`はそのFsで全荷重を受理したフォルダに限り、元入力SHA・モデル全体・履歴のチェックサム・物理残差を再検査する。JSONの10000と10000.0の同値な表記だけは許容し、署名を保つため元のモデルを使う。水圧・形状・許容値などが異なるモデルは拒否する。元の結果・モデル・強度履歴を`baseline_input`と`baseline_evidence`へ保存する。`--surface-layer`の引数を空にすると表層帯なしの元モデルを再現できる。

```powershell
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out srm_trial --surface-spacing .2
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out resumed_strength --baseline completed_fs097 --start-fs .97 --flow davis --step .01 --tolerance .005 --cohesionless-cell-area 40 --surface-layer --max-unknowns 6000 --memory-mb 2048
python tools/exssas/audit_scaling.py completed_trial --out E5000_audit --multiplier .5
```

`--surface-spacing`は摩擦性の自由面付近の境界を細分化し、元の形状を保持する。点数・未知数・メモリの上限は継続して適用する。`audit_scaling.py`は一様Eの厳密な倍率関係を使った再生監査であり、新たな非線形載荷や最小Fs探索ではない。ゼロの規定変位・同じ荷重と材料則に限り、変位とひずみをEの逆倍率で移し、別の弾性行列を組み立てて残差を再検査する。保存応力の差は構成上ゼロであり、独立に測った応力感度と呼ばない。νの変化にはこの倍率関係を使わず、別に計算する。

Excelへ保存済みの計算を取り込むと、`result.json`の`run_settings`で`model.json`が再現できることを照合してから、その材料・分割条件・上限を表示する。旧形式ではモデル中のE・ν・未知数上限・メモリ予算を表示し、生成時の分割設定は空欄にする。試行Fsが丸め許容差内で解析上限を超えた場合は、その試行Fsを保存し、推定区間は上限と同値の幅0で出力する。

継続計算では`CONVERGED_SRM_ESTIMATE`と載荷・強度履歴を維持する。シートの計算ボタンは独立Fsの段階載荷を行うため、保存試行の履歴や追加の境界細分を再現するには、`run_settings`と同梱手順のコマンドを使う。

```powershell
python -m pip install -r tools/exssas/requirements.txt
python tools/exssas/exssas_ground.py EXSSAS_input.xlsm --out ground.json
python tools/exssas/run_contact.py EXSSAS_input.xlsm --out trial --circle 35 54 38 --young 10000 --poisson .3 --spacing 4 --factors 1 1.1 1.2
```

円弧は明示した1面の試算で、全体最小値の探索ではない。円弧以外は`--moving-polygon polygon.json`を指定する。JSONは移動部分の閉じた座標列、またはrpfemの`witness.json`形式。EXSSASの横切らない線を物理的な支持へ変換しない。支持は底面XY・左右X、外水圧は指定内部水圧と同じAUTO、E・νは別途指定する仮定。

## 追加したモデル表現

- `interfaces[].contact=true`の面だけが滑り、残りの材料接合は結合を保つ。従来の2領域・1接触面の入力は維持。
- cとtanφを接触節点ごとの配列で指定できる。
- 有効応力表示で体積力を`b_total-grad(u)`とし、接合面には既知の`u*n`を加える。未知接合面力は全応力表示、返却境界力は有効応力表示。接触強度で水圧を二重に差し引かない。
- 静水圧を区分的なアフィン場として分割し、γt/γsatを全重量のまま保持する。水位線の範囲外はゼロ、水位端の水圧ジャンプを保持する。
- `--opening`は乾燥した切断面の開口・摩擦試算。各対応点のA/B両側を検査し、どちらかの水圧が1e-9 kPaを超えれば拒否する。部分水位のX端に重なる切断面でも、側の順序や`--body-patches`の有無で乾燥判定を変えない。拒否時は`opening_pressure_rejection.json`に対応点の番号、両側の座標・水圧・許容差を出力する。閉接触の摩擦計算に使う既存のA側代表圧力の契約は維持する。加圧開口の解析には対応しない。
- 隙間は幾何学的な`-(u_A-u_B)·n_A`で定義する。従来の対角成分に応じて向きを選ぶ処理を修正し、上側を既知量だけ引き離す独立試験で、正の隙間と引張力ゼロを確認する。
- `--opening --contact-milp`はNewton・ピボット法が停滞した場合の任意の候補探索。開口・固着・正負の滑りを、有限の変位・応力範囲内で分岐する。返却候補は元の構成則・境界残差・合力監査を通す。探索範囲不足、時間切れ、実行不能は破壊の証明ではない。512接触節点を超える問題や軟化モデルには使わない。探索範囲は`--contact-jump-bound`（モデル長に対する比率）、`--contact-traction-bound`（Eに対する比率）で明示できる。
- `--body-patches`は、水位区分を体積力の積分領域として保持し、弾性境界の未知数を増やさない。薄い湿潤区分を削除せず、γsatと圧力勾配を面積積分と同値の境界積分で評価する。区分内で水圧が不連続な場合は拒否する。部分水位の両端は明示的な境界として残す。

## 任意の釣合い互換離散化

`--equilibrium-compatibility`はdense演算子に限る実験的な離散化。剛体変位モードを補正したHの左零空間3成分を、領域ごとの力2成分・モーメント1成分の積分釣合い式へ置換する。その他の射影された境界方程式を保つ。既存の通常コロケーション計算の既定値は変えない。

`Hc=H(I-RR^T)`, `P=I-QQ^T`, `Hbal=P Hc`, `Gbal=P G-Q D^-1 F`, `fbal=P f-Q D^-1 B`。Rは剛体モード、QはHcの左零空間、Fは境界力の積分汎関数、Bは体積力の合力・モーメント、Dは単位調整。

釣合い式の残差に加え、元のコロケーション残差も出力する。元の残差やメッシュ依存性を確認せず、釣合い式の通過だけで精度を認定しない。背景：[剛体モードとBEMの釣合い](https://digitalcommons.mtu.edu/michigantech-p/3798/)。この実装を文献の方式そのものとは呼ばない。

極端に薄い水位区分では離散化が成立しないことがある。`--water-snap .00025`は、内部の水位頂点だけを近傍材料境界へ寄せる明示的な数値近似。既定値0では行わない。元Excel・地表・材料・水位範囲の両端は変更せず、全変位をJSONへ記録する。近似付きの結果を「元入力と完全一致」として扱わない。

## 結果と限界

`accepted`はその固定面・その離散化における接触条件と領域合力の合格で、全体最小Fsや物理破壊の証明ではない。最初の不合格を破壊点やFs=0として返さない。極薄要素、開口の解法、元の境界残差、メッシュ収束が未解決なら最小Fsは未確定とする。

幾何の節点合わせはパネル作成と同じ1e-9m精度で行い、切断面の端が丸め誤差で浮くことを防ぐ。領域の穴を捨てず、重複・面積変化・接合面の不一致は拒否する。体積力区分をまとめた場合も、水圧が不連続な水位線の両端は接合面として残す。標準の内部評価・塑性結合への未対応経路は引き続き明示的に拒否する。

区分体積力の内部評価は、明示的な`elasticbem.body_patches.interior_sources`（既知体積力の寄与だけ）と`interior_fields`（境界場に既知寄与を加えた有効応力・変位）から利用できる。`interior_fields(region, points, solution.displacement[k], solution.traction[k])`へ、対応する`problem.regions[k]`と、その領域の内部の座標を渡す。境界力にはソルバーが返した水圧オフセット込みの有効境界力を使う。物理破壊や塑性変形を解く機能ではない。

積分は点ごとの変位・応力の許容値を分配し、2回連続の精度改善を要求する。予算超過や精度未達は拒否する。単一区分との一致、区分境界上の評価、独立した体積Gauss積分、飽和柱の既知有効応力と変位を検査する。返却する精度推定は積分誤差に限られ、境界離散化・FMM・代数解の誤差や、地盤全体のFsを認定するものではない。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
python -m pytest validation/slip_surface_dd/2026-12-11 validation/slip_surface_dd/2026-12-06/fmm/test_fmm_contact.py validation/slip_surface_dd/2026-12-05/test_contact.py validation/slip_surface_dd/2026-12-05/test_search.py validation/slip_surface_dd/2026-12-06/regression/test_tension.py -q
```

追加試験は3層柱の接触面選択、結合面保持、定水圧の二重控除防止、飽和全重量と静水圧勾配、節点強度入力を確認する。第三者のEXSSASブックやVBAは同梱しない。


共通メッシュ生成は追加点を20,000点で制限し、上限到達や要求最大面積の未達を拒否する。細い交差部の品質改善を無制限に継続せず、未解決のメッシュを解析へ渡さない。角度制約を外す場合も明示的な指定を必要とし、材料境界・面積の検査を継続する。

## 強度低減の刻みと塑性セルの検証

`run_srm.py` の `--step` は通常の強度低減刻みです。非線形反復の上限または線探索の停滞に限り、受理済み履歴から刻みを半減して再試行します。通過後は1.5倍ずつ元の刻みに戻します。`--min-step`（既定0.001）と `--max-strength-trials`（既定100回、受理・棄却の合計）で再試行を制限します。予算を使い切っても数値的な棄却を破壊の証拠や上限には使いません。

```powershell
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out srm_checked --step .05 --min-step .001 --max-strength-trials 80 --spatial-limit .01
python tools/exssas/audit_plastic.py srm_checked --out srm_checked/audit.json --fractions .4 .75
```

`--spatial-limit .01` は全荷重での受理後、各セルの中心から各頂点へ40%・75%進んだ位置で有効応力を再評価します。降伏超過を `max(1 kPa, c, 応力のフロベニウスノルム)` で割った最大値が指定値を超えると、`UNRESOLVED_SPATIAL_VALIDATION` を記録し、推定値を空欄にします。最大超過位置・領域別集計は `spatial_audit` に残ります。許容値は解析者が設定する診断基準です。通過した場合も空間全体の安全性は保証されず、セル幅、境界分割や流れ則を変えた検討が必要です。

## 多層のすべり経路を比較する

`elasticbem.slip_surface_dd.search.SlipGraph.search_directions` は同じ積分点の応力から正負のせん断方向を別々に探索します。`cohesion`、`friction`（tanφ）、`pore_pressure` は定数、元の辺ごとの1次元配列、または `graph.weights.shape` と同形の積分点配列で指定できます。全応力を渡すときは正の間隙水圧を指定し、有効応力なら水圧は既定値0のままにします。

```python
paths = graph.search_directions(stress_xy, cohesion=c, friction=tan_phi, pore_pressure=water)
for sign, result in paths.items():
    print(sign, result.nodes, result.ratio, result.resistance, result.driving)
```

抵抗は `c + tanφ × max(圧縮法線応力 − 水圧, 0)`、駆動力は符号を保持して積分します。正味駆動力が正の方向だけを返し、該当経路がなければ空の辞書を返します。比は与えたグラフと応力場に対する候補の比較用です。すべり後の接触再配分、連続強度低減による全体安全率とは区別してください。

## 定常浸透流から有効応力を求める

`run_seepage.py` は、Excelから出力した2D弾性モデルに対して飽和定常浸透流を解き、間隙水圧と自重を弾性BEMに一方向に渡します。リポジトリのルートから、Python 3.13と新しい出力フォルダ名を使って実行します。

```powershell
python -m pip install -r tools/exssas/requirements.txt
$env:PYTHONPATH = 'source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS = '1'
python tools/exssas/run_seepage.py outputs/bem_vba_stage3/example/model.json tools/exssas/examples/steady-head.json --out seepage_run
```

[設定例](examples/steady-head.json)は、1 m四方の領域 `block` の左端で全水頭2 m、右端で1 m、上下で不透水としています。透水係数が2×10⁻⁵ m/sなので、単位奥行き当たりの流入量と流出量はそれぞれ2×10⁻⁵ m²/sです。

- `materials` に各領域IDの等方透水係数 `conductivity_m_s` と飽和時の全単位体積重量 `gamma_total_kN_m3` を設定します。水の単位体積重量は `gamma_water_kN_m3` で指定します。
- `prescribed_heads` の各 `segment` は外周上の線分の両端座標です。`head` は全水頭[m]です。2値の配列を指定すると始点から終点へ線形補間します。指定しない外周は不透水です。連結した領域ごとに少なくとも1本の水頭指定が必要です。
- 直線の二次境界要素で構成した穴なしの多角形を使います。材料間の共有辺は完全接合とし、両側の要素を一致させます。点だけの接続、競合する自重・水圧入力、曲線は扱いません。
- 浸透流は一次三角形有限要素で解きます。`max_area_m2` を減らして流量や応力の変化を確認します。`max_triangles` の初期上限は2000です。面積条件や上限を満たせないときは処理を止めます。

Y軸を上向きとし、全水頭 H から水圧 p = γw(H − y) を求めます。各三角形の有効体積力は (0, −γtotal) − ∇p です。外周で指定する力学条件には**有効表面力**を使います。全表面力から換算する場合は外向き単位法線 n に対して t′ = t + p n です。外水圧を自動で加える処理はありません。

`seepage.json` に節点の全水頭・間隙水圧、三角形ごとのDarcy流束、流入出量と残差を記録します。`seepage.vtk` をParaViewなどで開くと、三角形メッシュ上の全水頭 `head_m`、水圧 `pressure_kPa`、流束ベクトル `darcy_flux_m_s` を表示できます。`model.json` は水圧を組み込んだモデルです。`report.json` で力学側の収束・釣合いと内点評価を確認し、CSVや `solution.npz` で変位と有効応力を確認します。飽和を仮定するため負圧が生じる場合は停止します。自由水面、不飽和、非定常、変形による透水性の変化、弾塑性の強度低減との連成は対象外です。

## 構造解析の荷重組合せ

Excelから出力した model.json と下記の荷重ファイルで、単一領域の均一温度変化や、複数の弾性領域の外力・強制変位・自重を計算する。出力先は新規ファイルを選ぶ。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
python tools/exssas/run_structure.py outputs/bem_vba_stage3/example/model.json tools/exssas/loads_example.json structure_result.json
```

- `cases` の各ケースは、既知表面力 `traction`、既知変位 `displacement`、材料の単位体積重量 `gamma` に掛ける `gravity`、線膨張係数×温度差 `thermal_strain` の4量を指定する。省略値は0。重力を使う場合は各 material に gamma [kN/m³] を設定する。Excel標準例は無重量。
- `combinations` の係数を成分ごとに合算してから線形弾性解析を行い、組合せ後の応力テンソルから相当応力を求める。2D平面ひずみでは熱膨張が面外で拘束される。水圧・塑性・部分的な体積力は対象外。
- `sections` は直線辺からなる2D領域内の線分。始点から終点に向かい右側を正法線とし、法線方向を N、接線方向を V、線分中点まわり反時計回りを正の M とする。単位幅あたり、order とその2倍のGauss積分差も出力する。領域の外周・穴・接合を横切る区間は分割して境界から離す。端部の除外距離とメッシュ依存は利用者が確認する。
- Pythonの2Dモデルは同一領域に反時計回りの外周1本と時計回りの穴を複数指定できる。各ループを閉じ、穴の面にも境界条件を設定する。穴を含む場合は直線要素のみで、二次要素の中間点は辺の中点。交差、接触、穴の入れ子はエラー。Excelの輪郭入力は単一ループのまま。

## 層別材料と施工段階

EXSSAS追加ブックは「EXSSAS安全率」右側の F5:I24 で材料番号1～20の E [kPa]、ν、ψ [度] を指定する。空欄は C8・C9 と ψ=0 を継承する。c と φ、乾燥側・飽和側の単位体積重量は元ブックの SOIL を使用する。直接法では 0≦ψ≦φ。Davis換算は元のψ=0のみ。層番号は入力順と一致させる。

CLIは run_plastic.py、run_srm.py に `--layer 1,15000,.25,5 --layer 2,30000,,` を追加する。あるいは `--layer-materials layers.json` で `{"1":{"E":15000,"nu":0.25,"psi_deg":5},"2":{"E":30000}}` を渡す。run_contact.py のJSON指定はE・νのみ。強度低減時の引継ぎでは摩擦角とダイレイタンシー角の正接の比を固定する。保存試行の再読込時も層別の値を復元する。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
python tools/exssas/run_ground.py tools/exssas/ground_example.json ground_trial
```

- 地表から下向きの深さ [m] を使う水平多層モデル。入力例は仮想の2層。初期全応力は自重の積算、有効応力は全応力から静水圧を引いた値、初期の水平有効応力は K0 倍とする。[初期応力の考え方](https://docs.itascacg.com/itasca950/flac3d/docproject/source/modeling/problemsolving/initial_conditions.html)を参照。地盤の符号は圧縮・沈下が正。初期変位は0。
- 各段階の掘削深さ・盛土厚と重量・上載圧・地下水深は絶対値。省略すると前の値を保持し、埋戻しは盛土として与える。広い範囲の排水後の一次元ひずみを仮定し、初期からの追加水平応力は ν/(1−ν) 倍の鉛直有効応力変化。除荷・再載荷は任意の Eur、過去の最大応力を超えた部分は E から拘束弾性係数を計算する。盛土は上載圧として扱い、出力変位は残存原地盤の上端。掘削面の湛水、盛土自体の圧縮、応力再配分を伴う掘削は対象外。水平引張は警告を付ける。k [m/s] は記録用で、排水完了までの時間を計算しない。
- `footing` は原地盤への局所帯荷重を独立に2D弾性BEMで計算する。側面水平拘束、底面鉛直拘束、層境界は完全接合。反力不釣合い、側面距離、層厚、分割の影響を確認する。施工履歴には自動加算しない。
- 任意の `halfplane` に `{"E":15000,"nu":0.3,"strips":[{"left":-1,"right":1,"pressure":100}],"x":[-1,0,1,8],"reference_x":8}` を指定すると、均質半無限地盤の平面ひずみ表面核を対数積分し基準点からの相対沈下を出力する。絶対沈下は定まらない。
- report.json に条件・段階別深度分布・基礎の鉛直変位を、stages.csv と settlement.csv に作図用の数値を保存する。CSVの stage は初期状態が0で、その後は入力順。

## 基礎・構造と地盤の相互作用

均質な線形弾性体で、基礎の厚さ・接触応力・内部応力を見たい場合は `bem_footing` を選ぶ。基礎と全地層をともに平面ひずみの境界要素で表し、各材料の外周と接合面だけを分割する。密行列版には未知数上限を設ける。線形弾性の境界離散化と密行列の関係は[RICAMの解説](https://www.ricam.oeaw.ac.at/files/reports/08/rep08-26.pdf#page=5)を参照。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
python tools/exssas/run_interaction.py tools/exssas/footing_example.json compare.json
python tools/exssas/run_interaction.py tools/exssas/plate_example.json slab.json
python tools/exssas/run_interaction.py '@wall' wall.json
python tools/exssas/run_interaction.py '@pile' pile.json
python tools/exssas/run_interaction.py '@tunnel' tunnel.json
```

入力は m・kN・kPa。2Dは奥行き1 m。出力ファイルは新しい名前を指定する。

### 基礎の連続体BEM

- `footing_example.json` の analysis を `bem_footing` にするとBEMだけを実行する。Yは上向き。width は有限地盤の全幅で中心はx=0。地盤側面を水平拘束、底面を鉛直拘束する。原地盤の載荷増分を扱い、初期自重・地下水は加算しない。
- edges は基礎下面の境界区間の端点を左から並べる。pressure は各区間の真上に加える等分布圧力（下向き正）、任意の shear は右向き正。基礎の height・E・nu と地層の材料を独立に設定する。points は指定領域内の評価点。出力の変位と内部応力はY上向き・引張正、base の沈下と接地圧は下向き・圧縮を正とする。
- interface が `bonded` の場合は mu を省く。引張伝達時には警告が出る。`coulomb` は初期隙間0、乾燥、粘着なし、摩擦係数 mu>0、初回の単調載荷を仮定する。開離・滑りを許し、釣合いと相補性を検査する。すべての荷重履歴を再現する機能はない。
- 合力・モーメントの釣合いを拘束した解を用い、元の境界積分式の相対残差を solver.equilibrium_compatibility に併記する。端部の点応力には特異性があるため、接地圧の最大値だけで収束を判断しない。幅・底面までの距離・パネル長を変え、平均沈下や内部応力、残差を確認する。

#### 同梱例の分割を変えた照合

`footing_example.json` の `analysis` を `bem_footing` にして、`spacing` のみを変えた例。地盤幅12 m、基礎幅3 m、基礎厚0.6 m、乾燥した接触面の摩擦係数0.45。鉛直載荷は奥行き1 mあたり140 kNで、この例の3段階では滑りと開離はいずれも0だった。選点残差は各領域の `raw_collocation_relative` の最大値を百分率で示す。

| 指定間隔 [m] | 境界自由度 | 鉛直反力 [kN/m] | 平均沈下 [mm] | 補正前の選点残差 |
|---:|---:|---:|---:|---:|
| 1.00 | 414 | 140.000 | 7.7311 | 2.7003% |
| 0.50 | 816 | 140.000 | 7.6607 | 0.7851% |
| 0.25 | 1,620 | 140.000 | 7.6256 | 0.3659% |

反力が3段階とも載荷量に一致しても、沈下と選点残差には分割の影響が残る。最後の2段階の平均沈下差は約0.035 mm。これは同一モデルの分割感度であり、実地盤の沈下誤差を示す値ではない。`compare` で求めた間隔1 mの梁モデルの平均沈下は約7.9643 mm。梁は断面を一次元化し、地盤と区間中央で接触させるため、連続体モデルの変位と一致することは検証条件にしていない。

### 骨組・板と地盤BEMの連成

- `compare` は鉛直荷重と摩擦接触について、基礎BEMと単位幅のEuler–Bernoulli梁を同じ地盤上で比較する。梁の軸・曲げ剛性には E/(1−ν²) を使用し、荷重を各区間中央に集約する。梁の節点力を実際の地盤BEM上に一様配分し、直交2方向の単位荷重ごとの区間平均変位を連成に使う。接触点の集約や厚さ方向の変形に差がある。3区間の例では基礎BEMが7.731 mm、梁が7.964 mm。基礎BEMで spacing を1、0.5、0.25 mにした完全接合例の平均沈下は7.731、7.661、7.626 mmで、元の基礎側相対残差は2.70%、0.79%、0.37%。
- `frame` の節点座標は右・下向き、回転は時計回り正。各要素の a・b は0始まりの節点番号。EA [kN] と EI [kN m²]、全体方向分布荷重 distributed・distributed_end [kN/m] を指定する。接触 normal は構造から地盤へ向かう単位法線、gap は初期隙間、kn・kt は節点ばね [kN/m]。soil と接触区間 edges を指定すると地盤BEMを使う。ばねは任意の直列コンプライアンスとなる。指定しない例は擁壁の固定脚、杭の両側ばね、内圧を受ける多角形覆工の放射状ばね。部材両端の局所N・V・Mと接触状態を出力する。
- `shell` は平面長方形を組み合わせた4節点シェル。膜と曲げ・せん断を考慮し、辺中点のせん断ひずみを補間する。節点自由度は右手系の x,y,z と各軸回りの回転。面圧は周回順の正法線方向。中心の結果は局所の Nxx,Nyy,Nxy,Mxx,Myy,Mxy,Qxz,Qyz。solid/patches を与えると、各節点の並進を三次元BEM表面パッチの面積平均変位と一致させる。荷重は一様に配分し、パッチ中心は節点に合わせる。回転伝達、開離、曲面要素、大変形には対応しない。面内回転の安定化には微小なペナルティを使う。[4節点シェルの背景](https://opensees.ist.berkeley.edu/OpenSees/manuals/usermanual/640.htm)も参照。

## 圧密と水位変動

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
python tools/exssas/run_water.py tools/exssas/biot_example.json biot_trial
python tools/exssas/run_water.py tools/exssas/unconfined_example.json free_water_trial
python tools/exssas/run_seepage.py outputs/bem_vba_stage3/example/model.json tools/exssas/transient_example.json --out water_trial
```

### 弾性BEMと排水を双方向に連成する

`biot` は水平に重なる飽和土層を対象に、載荷前の平衡状態からの増分を解く。長方形の各小領域に対して2D平面ひずみ弾性BEMを構成し、側面水平拘束・底面鉛直拘束で解く。小領域内の過剰間隙水圧 p は一定で、各面に αp n の有効表面力を加える。小領域の体積変化は変位の境界積分から求め、貯留量変化 αΔV + VΔp/M と流出量を釣り合わせる。透水係数 k は m/s、Biot係数 alpha は既定1、inverse_M は 1/kPa で既定0。隣接領域間の流量は透水抵抗の直列和、時間積分は後退Euler。圧力だけを先に確定せず、変形を含む貯留行列を毎時刻解く。

- 地層は上から並べる。columns と各層の cells で水平方向・深さ方向の分割数を指定する。密行列のため全100セルまで。上端の load_kPa は圧縮正で、スカラーまたは列ごとに指定。最初の時刻0で非排水の瞬時載荷を与える。以降は各時刻の**絶対値**で更新し、省略項目は前回値を保つ。
- drained は top、bottom、left、right から選ぶ。既定は上面排水、ほかは不透水。排水面の過剰水圧 boundary_excess_kPa は既定0。過剰水圧は初期静水圧からの差であり、全水圧は別途確認する。飽和、微小変形、等方透水、線形弾性を仮定する。
- history.csv は上端の沈下、セル中心の過剰水圧と平均有効応力、累積水収支。沈下・直応力の圧縮を正、せん断はXY座標で出力する。report.json は内部の水頭勾配（横・深さ正）、貯留、排水境界別の流出、境界積分残差と相反性の差も記録する。
- [一次元圧密の照合方法](https://docs.itascacg.com/itasca940/flac3d/zone/test3d/Fluid/1DConsolidation/1dconsolidation.html)を参照。片面排水・時間係数0.2・80等時間刻みで、深さ4、8、16分割の平均圧密度は49.27%、50.06%、50.26%（理論値50.41%）。時間と空間の両方を変えて確認する。

### 自由水面と飽和浸透流を使い分ける

- `unconfined` は平らな不透水底をもつ水平一次元のDupuit–Boussinesq近似。両端の水位 left_m・right_m は底からの高さ。specific_yield は比産出率、recharge_m_s は面積当たり涵養量。初期の各セル水位を initial で指定でき、省略すると定常式から計算する。セル間流量は水深二乗の差に比例し、右向き正。結果に自由水面、面流量、勾配、水収支を含める。浸出面、乾燥域、不飽和土の保水特性は対象外。
- 既存の2D飽和浸透流では、各材料の specific_storage_per_m と history を加えると固定三角形格子で非定常解析を行う。初期は prescribed_heads による定常解。時刻ごとの heads は同じ境界順で、定数または端点値を指定する。seepage.json に全時刻の水頭、水圧、流速、勾配、水収支が入る。最後の時刻だけ有効応力BEMへ一方向に渡す。負の間隙水圧や矛盾した境界水頭は停止する。

## 安全率の細分化試験と独立したすべり面比較

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out srm_study --levels 3 --refine-ratio 1.5 --spatial-limit .05 --movement-limit .05 --area-limit .05 --mesh-fs-limit .005
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out path_trial --start-fs 1 --stop-fs 1.2 --step .05
python tools/exssas/run_stability.py tools/exssas/slope_example.json tools/exssas/search_example.json slices.json
```

### 強度低減経路の確認

- levels は最大6段階。既定では境界パネル長を refine-ratio で、塑性セルの許容面積をその二乗で割る。各段階で元の載荷から再計算する。異なる分割間で塑性履歴を転用しない。各段階の model.json・result.json に加え、最終到達時の三角形座標、相当塑性ひずみ、降伏関数、有効応力を plastic_cells.csv と plastic_cells.vtk に記録する。
- study.json の判定には、境界自由度とセル数が増えた連続2段階を使う。各段階で強度低減とセル重心以外の降伏検査が通過し、安全率差、外周変位の長さ加重RMSの相対差、塑性化面積率の差が設定内のときだけ推定値を記録する。塑性化は相当塑性ひずみが strain-threshold（既定0.00001）以上のセルで集計。基準は検証目的の入力値であり、設計上の許容限界は別に定める。
- 乾燥した粘着力ゼロの表層などから解析的な上限を得られない場合、stop-fs で強度低減経路だけを確認できる。指定値への到達、反復失敗、塑性化の大きさは個別に扱う。数値的な失敗を崩壊と見なさず、このモードでは安全率を算出しない。

### 弾塑性計算が止まるとき

`run_plastic.py` と `run_srm.py` の段階載荷で、同じ荷重段階の受理済み2状態から次の塑性未知量を予測する。予測の最大残差と残差の2ノルムが両方減る場合だけ初期値に使う。自重・水圧から上載荷重への切替や強度変更をまたがず、材料履歴には常に直前の受理状態を使う。各ステップの `load_predictor` で採否を確認できる。

Newton法の残差減少が停滞し、反復予算に余裕があるときは、1回に限り `R(p) + μ(p - p_parent) = 0` で再出発点を探す。p は塑性ひずみから換算した無次元の未知量。μを0.1から0.001まで下げ、元の残差が改善するときだけ補正候補として使う。補助反復は最大40回で既存の反復上限に含める。`continuation.stages` は補助計算、`residual_history` は元の方程式、`iterations_including_continuation` は両方を含む反復数。補助計算の途中では履歴を確定しない。元の方程式と独立な境界・構成則・釣合い検査を通過した試行だけを受理する。

セル中心で収束しても、内部の別の点では降伏条件を超えることがある。次のコマンドでは、境界を細分化しながら、前段階の最大超過の半分以上を示すセルを長辺で分割する。全点の超過がゼロなら全セルを分割する。境界パネルと地盤内部の支持セルは別々に設定される。

```powershell
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out local_study --levels 3 --adaptive-cells --spatial-limit .05
python tools/exssas/audit_plastic.py local_study/level_02 --out level_02_audit.json
```

- `--adaptive-cells` は2～6段階の新規計算用。面積指定は最初の分割に使い、以後は `run_settings.cell_splits` に従って再現する。各段階で載荷と強度低減を最初からやり直す。
- セル重心から各頂点へ40%・75%進んだ点を調べ、過去の最大超過点も同じ座標で再検査する。再検査点が新しい分割線に乗る場合は切断位置を中央からずらす。再検査値は最大値の判定に含め、面積加重平均には重複計上しない。
- `study.json` の `centroid_excess` はセル中心の最大正規化超過、`spatial_excess` は中心以外での最大値。各段階の `result.json` 内の `spatial_audit` に、セル別最大値・最大点の応力・過去の最大点の再検査値を記録する。局所分割で平均だけが下がっても、最大値が指定値を超える限り空間検査は不合格となる。
- この斜面試験での0.05は回帰比較用の値。解析対象に対する安全性や確定した全体安全率を示すものではない。

### セル内の降伏超過を調べる二次分布BEM

既存の固定強度試験または強度低減試験で保存した `model.json` と `result.json` を同じフォルダーに置き、配布版のルートから次のコマンドを実行します。以下の `checked/level_02` は検査する試行のフォルダーです。出力先には新しい名前を指定します。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python tools/exssas/run_quadratic.py checked/level_02 --out p2
python tools/exssas/run_quadratic.py checked/level_02 --verify p2/quadratic.json --out replay_p2
```

この検査は初期応力を三角形ごとに二次分布させ、同じ境界と自重で解き直します。元の試験の荷重・強度履歴と以前の最大超過点を読み込みます。前回の塑性状態を新しい経路の初期値に使いません。対象は平面ひずみ、乾燥した単一領域、上載荷重なし、c = ψ = 0、引張頂点処理あり、sin φ > 1 − 2ν、1～32個の三角形です。新規の直接法経路を使い、途中の履歴から再開した経路、地下水、多層地盤には対応しません。

出力 `quadratic.json` の各段階に二次分布の係数、セル中心の構成則、境界残差、力とモーメントの釣合い、検査点の降伏超過、ひずみ履歴から再計算した応力との差を保存します。`probes_01.csv` 以降の各行はセル番号（0始まり）、座標（m）、引張正の応力（kPa）、正規化降伏超過、構成則との応力差（kPa）です。

**`SAMPLED_YIELD_PASSED` は全強度段階の検査点で降伏超過が5%以内という意味です。** `sampled_flow_passed` が偽の場合、セル内部で塑性流れとの不整合が残っています。全体安全率は常に空欄です。この試験で既存のメッシュ収束判定を上書きしません。Excelの通常の実行ボタンからは起動しません。

### セル内の塑性流れを連成する検査

同じ入力条件で、局所の塑性ひずみを各点で更新する方法も選べます。計算と保存結果の再検査には同じオプションを指定します。

```powershell
python tools/exssas/run_quadratic.py checked/level_02 --integral-flow --out coupled
python tools/exssas/run_quadratic.py checked/level_02 --integral-flow --verify coupled/quadratic.json --out replay_coupled
```

初期応力を P = C εᵖ とします。境界積分と領域積分の主値には三角形ごとの二次近似 Pₕ を使い、評価点の特異項には局所の P を使います。二次近似で求めた応力 σₕ に対し、局所応力 σ は **σ + L P = σₕ + L Pₕ** とモール・クーロン則を同時に満たすように求めます。平面ひずみの Kelvin 解を微小円周上で積分し、初期応力の直接項を含めると、L の係数は面内平均成分で (1−2ν)/(2(1−ν))、面内偏差成分で 1/(4(1−ν)) です。

三角形ごとの106点で直前の塑性履歴を使い、中心での一致と、正の積分重みによる P と Pₕ のセル平均の一致を連立条件にします。自由表面の隣接パネルの継ぎ目にも降伏検査点を置きます。元の二次分布の降伏超過は計算点で2.4%以内、別の108点と既往最大点で5%以内を引き続き要求します。各自重増分と強度変更で三次元の主応力による材料更新をやり直し、局所応力、初期応力、積分方程式の相対残差をそれぞれ 10⁻⁸ 以下、セル平均の成分差を 10⁻⁸ kPa 以下とします。

| 出力 | 読み方 |
|---|---|
| `sampled_integral_flow_passed` | 連成した局所応力と各点の材料履歴の整合性 |
| `sampled_flow_passed` | 従来と同じ補正前の二次分布だけでの材料履歴の整合性 |
| `audit.integral.fitting` と `audit.integral.probes` | 計算点と独立検査点の残差、材料更新回数、投影による応力の変化量 |
| CSV の `local_sxx_kPa` 以降 | 連成後の応力、補正量、材料則との差、各増分の最大相対残差 |

`SAMPLED_INTEGRAL_FLOW_PASSED` は今回の離散化で局所の材料検査と元の降伏検査に合格したことを示します。投影による応力の変化量 `projection_correction_kPa` は空間近似に依存し、反復残差が小さくても残ります。境界と全体釣合いの検査は二次分布の積分に対するものです。局所応力場の全域での釣合い、解の一意性、メッシュ収束、設計安全率は保証しません。

### 自由面と拘束面が接する角の局所細分化

乾燥した単一領域の二次分布検査で、角付近の応力を詳しく調べるためのオプションです。次の例は左端 (0, 1) m から右端 (4, 3) m までの斜面用です。入力フォルダには直接法で作成した `model.json` と `result.json` が必要です。

```powershell
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --probes tools/exssas/corner_probes_example.json --out refined
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --probes tools/exssas/corner_probes_example.json --verify refined/quadratic.json --out replay_refined
```

- `--corner X Y` は局所の塑性流れの連成を有効にします。反時計回りの直線境界で、自由面と拘束面が接する凸角の端点を指定します。角に接する境界パネル2枚とすべての隣接三角形を同時に分割します。各三角形の対辺は変えず、元の境界条件を子パネルに引き継ぎます。
- `--levels` は分割回数（初期値1、1～8）、`--fraction` は角側に残す辺の長さの比（初期値0.5、0より大きく1未満）です。細分化後の上限は32セルです。新しい形状は `refined_model.json` に保存します。再検査では元の入力から再生成して照合します。
- 予測時に角の両側から外挿した変位差を抑え、角から放射状に配置した点、内部辺の両側、自由面直下の2列で降伏を検査します。変位差の成分は各段階の `audit.corner_gap_m` に記録します。最終反復では変位差の重みを外し、既存の残差基準をそのまま使います。
- 係数の反復が停滞した場合だけ、直前の確定履歴から強い重みの予測を省いて1回再試行します。`iterations` の最初の3項は通常の反復回数、追加の2項がある場合は再試行の回数です。材料履歴、力の釣合い、独立点での不合格を再試行で上書きしません。
- 各三角形の3辺に沿って計算点を84点加えます。別の深さ・位置に配置した60点と、角の放射線上・自由面直下の独立点を合否判定に使います。自動生成時は単一セルの内部にある点だけを使います。`--probes` を省略してもこの検査を行います。ほかの形状では例のファイルを外すか、実際の座標で `{"観測断面": [[0.12, 0.96], [0.25, 1.04]]}` の形式のファイルを用意してください。`--probes` 単独でも従来の計算に検査点を追加できます。
- 同梱例は角25点と斜面直下104点です。既往最大点と指定点は移動・除外しません。セル境界上では応力の評価側が決まらないため、その座標を表示して停止します。分割比を変える場合は同一の指定点で比較してください。

検査点群ごとの点数・5%超過数・最大値・位置は各段階の `audit.probe_groups` に、全点の応力は `probes_*.csv` に保存します。全段階のいずれかの点で5%を超えると `UNRESOLVED_SPATIAL_VALIDATION`、反復や物理検査が完了しなければ `UNRESOLVED_QUADRATIC_PATH` です。細分化しても収束するとは限りません。合格した場合も検査点の間の応力、メッシュ収束、全体安全率は未確定です。

### 自由面の分割と初期応力の予測

自由面のすぐ下では、隣り合う境界要素の端点変位の差が応力に強く影響します。境界パネルが地盤の三角形よりも密な場合に、次のオプションで分割の影響を確認できます。いずれも `--corner` と併用します。

| オプション | 計算内容 |
|---|---|
| `--surface-panels N` | 単一の直線・無載荷の自由面をN等分し、指定した角側の端部を `--levels` 回二等分します。最終的な自由面のパネル数はN＋分割回数です。拘束面、物性、荷重、地盤セルは変えません。 |
| `--joint-controls` | 自由面の継ぎ目の両側に、パネル数によらない3種類の深さで降伏条件の計算点を追加します。 |
| `--vertex-controls` | 地盤内部の三角形の頂点に対し、接する各セルの内側に降伏条件の計算点を6点ずつ追加します。境界パネル上の頂点は除きます。 |
| `--source-penalty W` | 予測段階で二次初期応力の係数の大きさと、両端が一致する内部辺上での係数の差を重みWで抑えます。初期値は0です。最終反復と保存結果の検査ではこの項を使いません。 |

再分割前の角部細分化で使う自由面の検査点も残します。重複分を除いた点は `original_surface`、再分割前後の境界自由度は `original_boundary_dof` と `boundary_dof` です。折れ線や複数の自由面、荷重のある面は再分割できません。`--fraction` は地盤三角形と拘束面の分割比です。`--surface-panels` を指定した自由面の端部には二等分を用います。

```powershell
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --surface-panels 4 --probes tools/exssas/corner_probes_example.json --out redistributed
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --surface-panels 4 --vertex-controls --probes tools/exssas/corner_probes_example.json --out with_vertices
```

内部の頂点近くで降伏超過が局所的に大きい場合は、`--vertex-controls` の有無を比較します。対辺を1対9、1対1、9対1に分ける各点に向かって、頂点から距離の0.75%と2%だけ入った点を使います。計算点は検査点には加えません。`--probes` に追加する検査点は両試行で共通とし、計算点との重複を避けてください。保存した結果の再検査では、計算時と同じオプションが必要です。

パネル数や重みは問題に応じて検討してください。パネル数を減らした場合の合格はメッシュ収束を意味しません。設定を変えた各試行を区別し、以前の不合格の記録も残してください。

### 連続する二つの角部細分化の応力比較

同じ入力を使い、同一の固定座標で独立に解いた結果を比較します。以下は分割回数を1から2に変える例です。

```powershell
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --levels 1 --source-penalty 0.75 --probes tools/exssas/corner_probes_example.json --out mesh_1
python tools/exssas/run_quadratic.py checked/level_02 --corner 0 1 --levels 2 --source-penalty 0.75 --probes tools/exssas/corner_probes_example.json --out mesh_2
python tools/exssas/compare_quadratic.py checked/level_02 mesh_1/quadratic.json mesh_2/quadratic.json --probes tools/exssas/corner_probes_example.json --out sensitivity
```

比較時に各メッシュの係数から材料履歴と応力を再計算します。両方の解析が全段階の検査に合格し、入力・設定が同一で、分割回数が1増え、境界自由度と地盤セル数がともに増えた場合だけ比較します。過去のCSVの編集は再計算に影響しません。

`differences.csv` は全強度段階・全固定点の補正前後の応力差、`comparison.json` は段階別の最大値、局所応力差の二乗平均平方根、最大位置を記録します。応力差には面外成分を含むテンソル差のフロベニウスノルムを用います。単位はkPaです。許容値を指定しなければ `MEASURED_ONLY` です。別途根拠のある許容値がある場合は `--stress-limit-kpa` を指定すると、全段階の固定点における局所補正後の最大応力差を判定します。固定点での一致だけでは、全域の収束や全体安全率は確定できません。

### 停滞後の別解探索と独立した静力学検査

通常の補正と補助方程式で改善できない場合、既知水圧の平面ひずみ解析では条件を限定して別の初期値を探します。対象は全セルが c = 0、φ > 0、ψ = 0 で引張頂点処理が有効な32セル以下のモデルです。面内と三次元の偏差成分を用いて最大6種類の初期値を作り、Powellのハイブリッド法で探索します。1回の探索で指定する関数評価の上限は800です。探索に用いた評価回数は `continuation.branch_search.evaluations` に記録します。元の方程式の残差を満たす候補のうち、直前からの塑性未知量の変化が最も小さいものを選び、従来の独立物理検査を通した場合にだけ採用します。

探索後の経路は一意と判断できません。`branch_review_required` が真なら、載荷経路は検討用に残し、固定強度試行と連続強度低減の両方で安全率を出力しません。空間検査が不合格のときはそのステータスを優先します。

直線の斜面、水平な固定底面、鉛直な側面の水平変位拘束、乾燥した単一の摩擦性材料、地震力・上載荷重なしの場合は、次の独立検査が使えます。水位線は全区間で底面以下とします。

```powershell
python tools/exssas/run_srm.py EXSSAS_input.xlsm --out checked_study --levels 3 --adaptive-cells --spatial-limit .05 --static-check
python tools/exssas/static_admissibility.py EXSSAS_input.xlsm --verify checked_study/static_check.json
python tools/exssas/static_admissibility.py EXSSAS_input.xlsm --out independent.json
```

- `--static-check` は直接法の分割試験に追加できます。既存のBEM結果、判定値、変位、塑性履歴は変更しません。
- `static_check.json` に、別途求めた圧縮正の一次応力場、節点座標、要素接続、検査値を保存します。すべての分割で要素の釣合い、境界条件、内部辺での表面力の連続、各頂点の厳密なMohr–Coulomb降伏条件を検査します。`--verify` は元入力と照合し、線形計画を再実行せずに検査を繰り返します。
- `study.json` の `static_peak_comparison` は、BEMの最大超過点と同一座標・同一強度で評価できる場合の比較です。内部辺に乗る場合は複数の側の値を記録します。
- `static_factor_interval` は静的許容応力場が得られた試行値と自由面の解析上限の間です。変位の適合性や流れ則を課していないため、非関連流れの崩壊安全率やBEMの空間収束を保証しません。線形計画が解けない場合も破壊と判定しません。

### 円弧と非円弧の候補探索

両端に標高差があれば、高い側から低い側をすべり方向とします。両端の標高が地表との交点判定の許容差内で等しい場合は、鉛直載荷を含めた駆動項が正になる向きに全スライスの底面傾斜をそろえ、反力・特異性を検査します。偏載を左右反転した場合も同じ条件です。駆動項が実質ゼロの候補は棄却します。

- 地盤は元の EXSSAS ブックまたは入力例の静的JSON。地表・すべり面の座標列は左から右に入力する。すべり方向は端部の標高差から決める。地震力、鉛直段差、外水の湛水、すべり底面の引張や材料境界との重複などはこの比較の対象外。棄却した候補は理由を記録する。
- 円弧は circles の [中心x, 中心y, 半径] または grid の直積で、地表との交点が2個の下側円弧を簡易Bishop法で評価する。非円弧は paths または path_families の節点標高候補を組み合わせ、補正係数を掛けない簡易Janbu法を使う。材料・水圧・上載圧の区間を分け、湿潤・飽和部分の面積で重量を積算する。spacing と元ブックの最大スライス幅の小さい方を使い、最小深さと横切り禁止線を確認する。方法と仮定の参考は [USACEの斜面安定マニュアル](https://www.publications.usace.army.mil/Portals/76/Publications/EngineerManuals/EM_1110-2-1902.pdf)。
- 出力は探索した範囲の最小値。探索の大域性も、BEMの解の正しさも保証しない。BEMの同一元ブックに対して `--srm srm_study/study.json` を付けると、元ファイルのSHA-256と空間判定を照合し、報告された推定値との差を表示する。単一段階の result.json の比較ではセル中心以外の検査通過を要求する。
- 検索JSONに `"sensitivity":{"samples":20,"seed":42,"cohesion_scale":[0.9,1.1],"phi_delta_deg":[-2,2],"water_delta_m":[-0.1,0.1]}` を追加すると、指定範囲を独立一様と仮定したラテン超方格サンプリングで候補探索を繰り返す。各シナリオで全層に同じ変化を適用し、方法別の分位点・1未満の件数・候補なしの件数を保存する。実際の破壊確率とは区別する。
