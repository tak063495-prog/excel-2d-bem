# P19 の先行実装と速度検証

対象は均質な等方材料の境界要素モデル。P8・P9 に依存する正式な工程判定は保留する。

## 実装

PR #14 の高速化案のうち、スカラー浸透流の遠方変換では軸の入れ替え・反転で同じ変換を共有し、十分に圧縮できる行列を低ランク化する。双極子の成分と符号も同時に変換する。Biot 連成では境界の近接積分を一度だけ実行し、GMRES で再利用する。変位・トラクション・圧力・流束の混合境界条件から局所前処理を作る。独立した直接積分で残差を評価し、必要なら残差を右辺にして再求解する。許容値は 1e-8。

3D 連成検証は非排水立方体にアフィン変位、静水圧、固有応力を与え、内部3点の変位と圧力を解析解および Dense と比較する。三角形12枚の二次要素と108枚の定数要素を別々に検証する。後者は遠方変換を含む。実地盤の多層・弾塑性履歴までの認定は別途必要。

## 再現

リポジトリのルートで依存パッケージと psutil をインストールし、以下を実行する。

```sh
OPENBLAS_NUM_THREADS=1 python validation/elastoplastic/P19/performance/check.py cube.json
python validation/elastoplastic/P19/performance/compare.py darcy2d timing.json 192 256
python validation/elastoplastic/P19/performance/compare.py darcy2d before-after.json 48 --base /path/to/previous-checkout
```

2D のサイズ引数は正方形の一辺の分割数。タイミングは各バックエンドを新規プロセスで起動し、初回を除いた3回の中央値とする。実行順は交互に入れ替える。直接残差監査と結果評価を含める。3D Darcy の単発測定は darcy_cube_results.json に収録した。300要素の測定では Dense が約2.2秒、FMM が約15.5秒であり、この規模の3Dでは Dense が速い。

108要素の3D Biot では遠方クラスタ対240組（対象点とソース要素の組で528組）を使い、独立残差は 5.10e-14、Dense との最大圧力差は 3e-13 kPa 未満。解析解との最大圧力差は両方式とも 0.0428 kPa で、定数要素の離散化誤差を含む。Dense は10.1秒、FMM は71.2秒（各1回）。二次要素12枚では解析解との最大圧力差は 0.000174 kPa。各評価点は biot_cube_results.json を参照。

2D 浸透流192境界要素では旧FMM 12.70秒、新FMM 3.87秒、Dense 1.61秒（中央値）。比較元は 8cf519992a8f3759631d45986c505e8fa7c8d093。計算結果と全試行は darcy_before_after.json に含めた。

Linux x86_64、Python 3.14.8、NumPy 2.5.5、SciPy 1.18.1、OpenBLAS 1スレッド。各回の場の誤差・残差・ピークRSS・起動込みの時間は darcy_scaling.json に収録。

| 境界要素 | Dense 中央値 | FMM 中央値 | 速度比 | Dense / FMM ピークRSS中央値 |
|---:|---:|---:|---:|---:|
| 768 | 50.36 秒 | 17.59 秒 | 2.86 倍 | 979 / 181 MiB |
| 1024 | 80.88 秒 | 21.98 秒 | 3.68 倍 | 1671 / 202 MiB |

続くCPU改良での同一環境比較、3Dの追加規模、前処理の採否は [CPU高速化検証](cpu/README.md) に記載した。
