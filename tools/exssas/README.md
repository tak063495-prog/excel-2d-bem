# EXSSAS多層地盤のBEM接触試算（検証中）

元Excelのマクロを実行・転載せず、12層などの多層入力を読み取る入口。元ブックを保存せず、材料・γt/γsat・γw・部分水位・上載荷重・探索条件を区別してJSONへ残す。保存済みのFsは解析入力に使わない。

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
- `--opening`は乾燥した切断面の開口・摩擦試算。加圧された切断面の開口は未検証として拒否する。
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

幾何の節点合わせはパネル作成と同じ1e-9m精度で行い、切断面の端が丸め誤差で浮くことを防ぐ。領域の穴を捨てず、重複・面積変化・接合面の不一致は拒否する。体積力区分をまとめた場合も、水圧が不連続な水位線の両端は接合面として残す。`body_patches`の内部応力・塑性結合は未対応で、境界以外の未対応経路は明示的に拒否する。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
python -m pytest validation/slip_surface_dd/2026-12-11 validation/slip_surface_dd/2026-12-06/fmm/test_fmm_contact.py validation/slip_surface_dd/2026-12-05/test_contact.py validation/slip_surface_dd/2026-12-06/regression/test_tension.py -q
```

追加試験は3層柱の接触面選択、結合面保持、定水圧の二重控除防止、飽和全重量と静水圧勾配、節点強度入力を確認する。第三者のEXSSASブックやVBAは同梱しない。
