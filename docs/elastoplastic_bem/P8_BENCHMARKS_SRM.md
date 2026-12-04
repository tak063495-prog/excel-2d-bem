# P8 ベンチマーク / SRM（実装・検証中）

**P8 gate は未達。main マージ不可。** P7 と自己積分修正は main に反映済み。
Case1〜4 は確定済みの JSON を使用し、参照 Fs に合わせた入力変更は行わない。

`benchmarks.py` は非凸斜面の厳密な支持分割、角付近を細分化する二次境界、
厚肉円筒と有限領域の帯基礎入力、独立な円筒 Tresca 参照解を提供する。
`BenchmarkProblem` は既存 P6 の固定行列から列を直接取り出す。
既存の基底作用による組立との6条件比較は、A/L/Q/R/b/既知ひずみ/S が byte 単位で一致。
物理残差・積分・局所構成則・履歴・許容値は P6 を継承する。

`StrengthReduction` は固定支持分割で c/F, atan(tan(phi)/F), psi=0 を使用する。
重力載荷と強度低減を別フレームに保存し、各フレームの全塑性履歴を保持する。
失敗は UNDETERMINED であり、Fs や崩壊側区間を返さない。重力載荷完了前の
強度低減、載荷順序逆転、古い試行の受理、異なるモデルの再開を拒否する。
支持点を追加する場合は、受理済みの重力・強度低減の全経路を処女状態から再生する必要がある。
この固定支持 SRM ドライバは適応再メッシュを実装していない。

## 候補実装の診断（最終 gate 回帰ではない）

- 拘束自重柱: 独立な釣合い・弾塑性解と履歴が一致。Fs の検証ではない。
- 斜面支持 h=4/2/1: 面積158、包含・非重複・完全被覆を確認。
- Case1〜4 の境界 h=2 は初回重力0.1で合力誤差1.47e-6。全て未判定。
- 斜面境界の弾性診断: h=1 一様は4.62e-7、h=1 grading=3 は4.48e-8、
  h=0.5 grading=3 は5.80e-9。後二者は既定の合力基準1e-7を満たす。
- 円筒 angular=8/radial=4, h=.025/grading=3: 塑性化後 p=10 まで物理基準を満たすが、
  独立な内点比較は応力14.22%、変位1.88%。空間精度 gate は未達。
- これ以前の粗い円筒・自己積分修正前の失敗も `P8/probes` に保存。
  計算完了を PASS に置き換えない。

## 再現

リポジトリ直下で Python、NumPy、SciPy、threadpoolctl を使用する。BLAS=1。

```powershell
.venv/Scripts/python.exe source/elastic_bem_unified/verify_benchmark_assembly.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_srm_history.py
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py cylinder --angular 16 --radial 8 --boundary-h .025 --grading 3 --loads .5 .75 .9 1 --out validation/elastoplastic/P8/cylinder_a16_r8
.venv/Scripts/python.exe source/elastic_bem_unified/run_benchmark.py Case1 --initial-strength .4 --boundary-h 1 --grading 3 --support-h 4 --out validation/elastoplastic/P8/Case1
```

各ケースは入力・source SHA/ハッシュ・受理履歴・物理残差・失敗理由を保存する。
`run_benchmark.py` の COMPLETED_EQUILIBRIA_ONLY は P8 合格を意味しない。

## 独立参照と残作業

厚肉円筒は半径方向の釣合い、st-sr=2c、平面ひずみ、塑性非圧縮性から導出。
初期降伏 p=c(1-a²/b²)、限界 p=2c log(b/a)。限界以上の一意変位を仮定しない。
曲面を直線弦で近似するため、角度分割による幾何誤差も収束させる。

帯基礎は関連 phi=psi=0・無重量・粗い剛体パンチの条件を使う。
半無限体の目標 q=(2+pi)c は [Itasca の検証問題](https://docs.itascacg.com/itasca930/flac3d/zone/test2d/VerificationProblems/PrandtlsWedge/PrandtlsWedge-2d.html) に対応。
本実装は有限閉領域なので、領域寸法・境界・支持・変位枝・塑性機構の収束が必要。
3D 円形基礎は粗滑条件で参照係数が異なる。値を混用しない。

未完了: 円筒の支持/角度/増分収束、帯基礎の限界枝・機構、複数材料斜面、
Case1〜4 の SRM/独立静的比較、3D 円形基礎・混在の P8 検証、段階終了時の全回帰と静的レビュー。
これらを通過するまで P8 は Draft、P9 以降には進まない。
