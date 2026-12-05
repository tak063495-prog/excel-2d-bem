# P10〜P14 Python 水理・線形連成

対象は飽和・等方透水・微小変形の有限領域です。水頭は m、圧力は kPa、透水係数は m/s、体積流束は m/s です。2D の積分流量・質量は単位奥行き当たりです。力学は平面ひずみまたは 3D の等方線形弾性を使用します。既存の Excel/VBA と乾燥力学 API には変更を加えていません。

検証では 2026-12-05 の [P8–P19 統一V&V・用途別合格基準 v3](https://github.com/tak063495-prog/excel-2d-bem/blob/4854e784dc65096f441197ad4007aead8856fd15/docs/elastoplastic_bem/P8_P19_VALIDATION_POLICY_V3.md) を使用します。主な閾値は境界・連成残差 1e-8、合力・独立質量 1e-7、同一離散根比較 1e-6 です。用途別の圧力・沈下・流量は個別に判定します。ブランチは `main` の `d656b0c` から作成しました。既存の P9 リリース認証は別工程です。

## Python API

- `elasticbem.seepage.solve_seepage` は `HydraulicRegion(mesh, conductivity, boundary)` とパネル対 `HydraulicInterface((region_a, panel_a), (region_b, panel_b))` を受け取ります。外面境界はパネル番号をキーに `("head", h)`、`("pressure", p)`、`("flux", j_n)` を指定します。値はスカラーまたは座標配列を受け取る関数です。界面は一致メッシュが必要です。純 Neumann では領域連結成分ごとに外向き流量と源の整合を検査し、境界積分平均水頭を指定します。内点と各側の境界値を取得できます。
- `elasticbem.poroelastic.OneWayElasticity(model).solve(pressure_cells, alpha)` は既存の弾性モデル、完全接着界面、重力と P2 の固有応力作用を再利用します。圧力は領域ごとの `PressureCell` に指定します。各係数は支持セル中心を基準にした次数 0〜2 の多項式です。流体と力学の圧力補間は利用側が指定します。力学の境界条件には全表面力、重力には飽和混合体の全単位体積重量を使用します。評価結果には全応力・有効応力・圧力を含みます。
- `elasticbem.poroelastic.backward_euler_seepage` は `FluidHistoryCell` の旧圧力、全体積ひずみ増分、流体源を用いて 1 ステップ進めます。正の貯留を持つ領域では、互いに重ならず領域を覆う支持セルが必要です。修正 Helmholtz の履歴作用を支持セル面上の積分と半径方向数値積分で計算します。定常核・ゼロ貯留も扱います。
- `elasticbem.hydro_bem.FixedStressBEM` は同一地域分割の弾性 BEM と水理 BEM を結合します。圧力と全体積ひずみは凸支持セル上で一次補間します。`state_from_fields` が作る初期状態を `advance` に渡します。初期応力と初期圧力の整合は入力時に与えます。`monolithic=True` では独立に組み立てた応答ブロックを同時に解きます。物理残差と独立質量台帳を通過したステップだけを返します。旧状態は不変です。零貯留かつ完全閉鎖の連結成分は圧力零空間の連成処理が必要なため明示的に拒否します。
- `elasticbem.poroelastic.LinearBiotStep` は小規模な独立ブロック比較用です。境界 BEM の空間離散化を別途監査するため、Terzaghi の一次元 Galerkin 解にも使用します。

## 再現

```bash
cd source/elastic_bem_unified
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verify_hydro.py /tmp/hydro-report.json
OPENBLAS_NUM_THREADS=1 python verify_hydro.py /tmp/hydro-p14.json P14
```

末尾に検証名の接頭辞を指定すると対象を限定できます。検証スクリプト内に固定メッシュ生成条件、物性、境界・初期条件、解析式を収録しています。症例ごとの誤差・閾値・時間、Linux 実行環境、ピーク RSS、ソース SHA-256 を JSON に保存します。3D の三段階分割は dense 行列と近接・自己積分を毎回構築するため実行に数分を要します。

Terzaghi は一次元の保存形離散化と Fourier 解を比較します。Mandel と Cryer はそれぞれ平面ひずみと球対称の縮約方程式を用い、固有関数級数と Galerkin 離散化の圧力時刻歴を照合します。独立参照が揃った段階で、実際の BEM 解との比較には荷重制御の剛体載荷板と曲面領域を覆う履歴支持の検証が残ります。

- [GEOS の Mandel 検証例](https://geosx-geosx.readthedocs-hosted.com/en/develop/docs/sphinx/advancedExamples/validationStudies/poromechanics/mandel/Example.html)
- [PyLith の多孔質弾性実装と Mandel・Cryer 検証](https://academic.oup.com/gji/article/235/3/2442/7283140)

### 片面排水の時刻歴と連成回帰

`verify_axial_drainage.py 64 32` は単位正方形の一面を排水し、初期過剰圧を 1 kPa として時刻 0.2 まで進めます。旧全水頭の軸方向スプラインから修正 Helmholtz 方程式の特解を積分し、境界条件は二次元 BEM で解きます。断面平均を次のステップに引き渡す際、独立した面積積分と平均値を一致させます。Fourier 解は誤差の評価にのみ使用します。

境界各辺 8、16、32、64 分割、時間 32 分割の最大増分質量誤差はそれぞれ 4.17e-5、4.22e-6、4.15e-7、3.63e-8 でした。64 分割で累積質量誤差は 4.78e-9、最終圧力の相対誤差は 1.56%、累積排水量の相対誤差は 0.661% でした。

Terzaghi の二次元連成計算（境界32分割、支持4分割、時間刻み0.01）では、最大増分質量誤差1.53e-5、圧力誤差4.00%、初回を含む最大累積排水誤差11.39%を記録しました。Mandel（境界32分割、支持2分割、時間刻み0.01）の圧力誤差は6.31%、中心圧ピーク時刻は0.10（参照0.09）でした。P13、P14の工程判定にはこれらの誤差改善とCryerの実BEM時刻歴が必要です。
