# P10〜P14 Linux 検証

最新の工程判定は[非定常浸透と線形圧密の回帰](transient/RESULTS.md)、圧力投影の原因分析は[保存修正の検証](pressure_projection/RESULTS.md)に記載しています。以下は初回実装時点の記録です。

実装と入力の再現手順は [P10〜P14 Python 水理・線形連成](../../../docs/elastoplastic_bem/P10_P14_PYTHON.md) を参照してください。数値・閾値・経過時間・ピーク RSS・実装ハッシュは [report.json](report.json) に保存しています。

| 工程 | 判定 | 実行した検証と認証範囲 |
| --- | --- | --- |
| P10 定常浸透 | PASS | 2D・3D、各3段階分割。一様勾配、水頭と水圧の変換、二層直列、不透水・零流量、純 Neumann ゲージ、不整合拒否、界面流量・領域収支を比較。 |
| P11 線形片連成 | UNDETERMINED | 2D・3D 静水圧柱と 2D 異材接着柱を解析式で照合。独立 FEM との比較、3D 異材の認証が残る。 |
| P12 非定常拡散 | UNDETERMINED | 2D・3D のシフト付き製造解、ゼロ貯留、時間刻み3点、独立体積積分、BE 一次時間収束を確認。初期・境界層、流出を伴う累積排水と空間収束の認証が残る。 |
| P13 線形 fixed-stress | UNDETERMINED | 同一離散根との比較、Terzaghi の独立一次元空間分割3段階、実際の BEM を用いた非排水の fixed-stress・monolithic 比較を実施。排水型 Terzaghi の BEM 本体による時刻歴・排水量・t50/t90 の認証が残る。 |
| P14 多次元 Biot | UNDETERMINED | 非排水の連成 BEM、alpha=0、低貯留・低透水ケースを検証。Mandel・Cryer の参照圧力時刻歴は独立 Galerkin 解と固有関数級数で照合。対応する BEM 時刻歴、過剰間隙水圧ピーク・沈下、多材料・低貯留・時刻刻みの組合せ掃引が残る。 |

自動検証72件はすべて PASS でした。Linux での合計実行時間は 188.6 s、ピーク RSS は約 480 MiB でした。

- P10 の内点水頭最大絶対誤差は 8.92e-9 m、Darcy 流束最大絶対誤差は 1.10e-9 m/s でした。
- P11 の最大相対合力残差は 1.42e-8 でした。
- P12 の独立履歴作用の最大相対差は 6.06e-15、製造解の相対質量残差は最大 3.09e-8、BE の観測時間次数は 1.02 と 1.01 でした。
- P14 の非排水 BEM での固定応力法と monolithic の最大相対圧力差は 4.60e-10、最大相対質量残差は 3.75e-9 でした。

P13 の粗い排水 BEM 診断では、境界1分割・履歴支持1セル・dt 0.1 s の最初のステップにおいて、独立質量台帳の相対残差は 9.886e-2、絶対残差は 4.424e-5 m³/m でした。ソルバーはこのステップを棄却しました。再現はリポジトリ直下で `PYTHONPATH=source/elastic_bem_unified OPENBLAS_NUM_THREADS=1 python validation/elastoplastic/P10_P14/drained_probe.py` を実行します。

初期実装ではシフトの違いによる固定点のずれ、および非排水試験で質量残差 2.82e-7 が出ました。物理方程式の解を固定点とする補正と、定数水頭を境界積分式で保持する処理を追加し、閾値を維持したまま再検証しました。独立 BEM と Galerkin の検証結果は症例名で識別できます。

乾燥系の回帰は `verify_baseline_edges.py` の既存23症例を Linux で実行し、全件 PASS でした。Windows 実測と P9/P19 のリリース認証は対象外です。
