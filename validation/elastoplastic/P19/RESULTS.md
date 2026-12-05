# P19 水理・Biot FMM

基点は PR #14 と P10〜P18 を統合・検証した `f09c7cf`。P19の数値検証対象は `39b3cfae`。工程全体の判定は未確定。

## 実装と再現

* `solve_seepage(..., backend="fmm")` は2D・3Dの定常Laplace・後退Euler修正Helmholtz境界積分をChebyshev多重極展開とGMRESで解く。異材界面では水頭を共有し、法線流束を逆符号にする。純Neumann成分ごとに適合条件とゲージを確認する。各求解の近接疎行列と遠方変換をKrylov反復で再利用し、直接積分した境界残差を独立に検査する。
* `SeepageResult.evaluate(..., backend="fmm")` は水頭・水圧・流束を返す。`FixedStressBEM(..., hydraulic_backend="fmm")` は圧力投影と増分内の流体求解に同じ選択を適用する。体積源積分は直接法。過渡の積分質量を追加拘束する最小二乗問題ではDense経路を使う。既存の固定u–p消去と材料更新を再利用する。
* `BiotDomainStep(..., backend="fmm")` は均質な2D平面ひずみの混合境界条件と荷重制御剛板を扱う。`evaluate` と `hydro_state` も `backend="fmm"` を受け付ける。近接・自己積分と履歴体積源は直接積分し、遠方境界の変位・水圧・全表面力・流束をP17基本解で結合する。3Dでも単層・二重層の作用を検証した。3Dの有限領域連成Biot境界求解は対象外。
* `auto` はDenseを選択する。今回の試験規模で全求解のFMM自動採用に必要な速度向上は確認できていない。

リポジトリのルートから次を実行する。NumPy、SciPy、threadpoolctl を使用する。Windowsで性能測定を再現する場合はピークワーキングセット取得用に psutil も必要。

```sh
python validation/elastoplastic/P19/run.py results-p19
```

## 証拠

[水理単層・二重層と各方向勾配](layers.json) ／ [Biot基本解の単層・二重層](biot.json) ／ [異材と純Neumann](interfaces.json) ／ [時間刻み変更時の修正Helmholtz作用](transient.json) ／ [拘束柱の載荷・塑性化・除荷、強度低減](confined.json) ／ [Terzaghi・Mandel初回増分](drainage.json) ／ [独立プロセスの時間とピークRSS](benchmark.json)。

核別比較は各層に別個の乱数密度を与え、各出力成分の相対誤差を1e−5以下とする。遠方対の実行も必須とした。性能試験は同一の定常一様勾配問題で、独立な三角形一次FEM、Dense、FMMの水頭・流束・全流量を同じ解析解と比較する。各手法・規模について新規プロセスを1回ずつ実行した。総時間は起動・メッシュ生成・求解・照合・結果書込みを含む。RSSはプロセスのピーク値。これは弾塑性圧密の総履歴性能を示す試験ではない。

P19の正式releaseにはP18を含む先行工程の認証、複雑な用途での全履歴・質量と同精度FEMとの比較、弾塑性連成の大規模総時間・メモリ評価が残る。


2D・3Dの各単層・二重層の最大成分相対差は水理 2.00e−7、Biot 2.11e−7。2D平面ひずみの初回増分では、対称性を使った独立一次元Galerkin FEMと照合した。3点の過剰間隙水圧ベクトルの相対差はTerzaghi 3.02e−5、Mandel 5.26e−5、沈下差はそれぞれ1.29e−7、4.09e−5以下。非排水拘束柱では全3増分の圧力、沈下、塑性ひずみテンソルをPR #14統合時のDense記録と比較した。

[追加性能試験](scaling.json)では同じ問題を192、384、512、768境界要素へ拡大した。768要素ではDense 33.23秒・978 MiB、FMM 54.95秒・240 MiB。今回の全7規模でFMMが総時間でDenseを上回る条件は得られなかった。追加の4規模は次のコマンドで指定できる。

```sh
python validation/elastoplastic/P19/benchmark.py scaling.json 48 96 128 192
```


[Windows Server 2025 と Ubuntu の同一コミット実行](https://github.com/tak063495-prog/excel-2d-bem/actions/runs/47467143502)で7種類の検証出力を再現した。両ジョブのアーカイブのSHA-256を確認し、保存した拘束柱3増分の全自由度を照合した。水圧の最大OS間差は2.18e−14 kPa、沈下は1.31e−18 m、塑性ひずみテンソルは4.60e−20以下。[OSごとの結果と差分](cross_os.json)。

48・96境界要素について、別途ウォームアップ1回と本計測3回を実施した。中央値のDense/FMM総時間比は順に 0.487、0.326。連続2規模で1.2倍以上という自動採用基準は未達。[反復別実測値](repetitions.json)。

同じ実装コミットの最終確認でP10〜P14の全105件が再合格。既存のP15/P16、P17、P10〜P18統合試験は保存済みの数値報告と完全一致した。P18の4試験群も合格し、3D BEMの全連成・縮約間の最大相対履歴差は4.14e−13、最大相対質量残差は4.62e−10。[回帰の各閾値・実測値とrelease判定](regression.json)。
