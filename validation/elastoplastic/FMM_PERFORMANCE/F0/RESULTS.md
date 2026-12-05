# PR #14 FMM の初回高速化

基準は PR #14 の計画コミット `4f0c08f`。計測は P7 の平面ひずみ・全領域塑性化の入力を使い、4つの荷重増分を受理して履歴を保存するまでを対象とした。各方式を別プロセスで実行し、完全なウォームアップ1回を除く3回の中央値を比較した。BLAS は1スレッド。各増分で全境界未知量・全支持点の応力と塑性ひずみを Dense 参照と比較した。

## 高速化の内容

- 弾性 GMRES に渡す境界自由度の展開と局所前処理を、固定インデックスと小行列の一括適用に変更。
- 遠方相互作用がゼロの作用では、階層のモーメント・伝播・補間を省略。近傍の直接作用を使用。
- 境界 M2L の固定順序の走査で、全翻訳がキャッシュに入らない場合も容量内の行列を保持。次の走査での全ミスを防いだ。
- 局所構成接線を点ごとの小行列で適用。全点分のゼロ要素を含む行列を廃止し、接線の保存量を状態点数に比例させた。
- 境界から内点への既存のひずみ写像を、全境界基底の逐次適用から、既知の自由度配置への直接配置に変更。行列 L 自体は保持。
- 最終認証では、直接境界積分の1回の組立から変位側と表面力側の寄与を個別に計算。各寄与で残差を正規化し、独立直接認証・受理閾値を維持。

## 測定と回帰

NumPy 2.3.5・SciPy 1.18.1 の結果。括弧内はプロセスピーク RSS の中央値（MiB）。

| 境界自由度 / 状態点 | 基準FMM | 改善FMM | 総時間短縮 | Dense |
|---:|---:|---:|---:|---:|
| 24 / 1 | 0.82 s (81.5) | 0.72 s (79.6) | 12.9% | 0.61 s (79.6) |
| 48 / 4 | 4.24 s (85.5) | 2.67 s (82.1) | 36.9% | 1.83 s (81.9) |
| 72 / 9 | 9.93 s (89.3) | 7.01 s (82.8) | 29.4% | 5.04 s (82.0) |

[最終集計](report.json)・[全測定行](raw_timings.csv)・[NumPy 2.5.5 の初回測定](numpy_2_5_5/report.json)・[F1 境界作用計測](../F1/RESULTS.md)。96境界自由度・16状態点の追加回帰では、塑性源の実遠方相互作用が変位64・ひずみ4で、4増分を Dense 参照と比較した最大相対差は 8.6e−11。[遠方源を含む履歴回帰](far_coupled_smoke.json)。

[F0 の基準プロファイル](profile_baseline.log)では弾性逆作用が累積1.598秒、FMM 経路の直接認証が0.658秒。[初回修正後のプロファイル](profile_initial_optimization.log)ではそれぞれ0.677秒、0.589秒だった。これらは入れ子のプロファイル値で加算しない。採用比較には別計測の全プロセス時間を使う。NumPy 2.5.5 では平面応力の混合条件1件が最終荷重の線探索で停止した。基準と変更後で残差履歴が一致し、依存定義の NumPy 2.3.5 では両方が合格した。

既存の源作用22件、2D・3D連成8件、境界作用12件、乾燥力学の縮約8件および互換回帰を確認した。接着界面のひずみ写像は従来の全基底評価とビット単位で一致した。[回帰集計](regression.json)。

総時間を測った3ケースは遠方相互作用ゼロで、全て Dense の方が速かった。F1 は遠方相互作用のある境界作用単体を検査する。FMM の Dense に対する性能採用判定、P8 実荷重履歴、大規模でのメモリ比較、L の行列不要化は継続課題。

## 再現

```sh
git worktree add --detach /path/to/fmm-baseline 4f0c08f
python validation/elastoplastic/FMM_PERFORMANCE/F0/compare.py /path/to/fmm-baseline . /tmp/fmm-full
python validation/elastoplastic/FMM_PERFORMANCE/F1/boundary_scaling.py /path/to/fmm-baseline . /tmp/fmm-boundary.json
python validation/elastoplastic/FMM_PERFORMANCE/F0/verify.py 2d /tmp/fmm-coupling2d
python validation/elastoplastic/FMM_PERFORMANCE/F0/verify.py 3d /tmp/fmm-coupling3d
python validation/elastoplastic/FMM_PERFORMANCE/F0/verify.py bonded /tmp/fmm-bonded
python validation/elastoplastic/FMM_PERFORMANCE/F0/verify.py source /tmp/fmm-source
```
