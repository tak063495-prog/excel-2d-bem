# 内部変位不連続 BEM 検証（2026-12-05）

基点は `e49a32306d899409480b856d5a5300cd76ad7593`。新しい計算入口は `elasticbem.slip_surface_dd`。乾燥・平面ひずみを対象とし、内部応力は直接積分または P7 の近接／遠方分割で評価する。摩擦界面の解法は適合する直線パネル、閉じた面、ゼロダイレイタンシー、Dense の弾性作用を使用する。開口（法線分離）、外部流体との連成、探索面を変えた際のすべり履歴移送は未対応。

## 再現手順

リポジトリ直下から実行する。実測には Python 3.12、NumPy 2.5.5、SciPy 1.18.1、threadpoolctl 3.8.0、回帰には psutil 7.2.2 を使用した。各コマンドの終了コードを保持したままログを保存する。

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r source/elastic_bem_unified/requirements.txt psutil==7.2.2
export PYTHONPATH="$PWD/source/elastic_bem_unified"
v=validation/slip_surface_dd/2026-12-05
set -o pipefail
python "$v/test_search.py" -v                2>&1 | tee "$v/v1-unit.log"
python "$v/run_v1.py"                        2>&1 | tee "$v/v1.log"
python "$v/run_v1.py" --sensitivity          2>&1 | tee "$v/v1-sensitivity.log"
python "$v/run_v2.py"                        2>&1 | tee "$v/v2.log"
python "$v/test_contact.py"                  2>&1 | tee "$v/v3.log"
python "$v/run_v4.py"                        2>&1 | tee "$v/v4.log"
python "$v/run_v5.py"                        2>&1 | tee "$v/v5.log"
python "$v/verify_srm_acceptance_v2.py"      2>&1 | tee "$v/v6-policy.log"
python "$v/run_v6.py"                        2>&1 | tee "$v/v6.log"
bash "$v/run_regressions.sh"
```

## 判定の根拠と適用範囲

- V1 は応力探索比の診断。V2 は有限閉領域の一様帯荷重で弾性応力と端部距離依存を確認。V2 の弾性探索値を Prandtl 極限荷重に読み替えない。条件と式は [V1–V2](V1-V2.md) に記録した。
- V3 は一様解のあるブロックで固着、正逆すべり、除荷・履歴、引張反力の拒否を検証。DP の定量比較は [V3](V3.md) に記録した。
- V4 の水平ブロックは (F=1.400) で限界にあり、(F=1.404) では必要水平力が Coulomb 最大抵抗を 0.02279 kN/m 上回る。斜面では各領域と全体の力を既存 P8 と同じ物理式（表面力のノルムの積分と体積力ノルム）で正規化する。いずれかの独立合力が 1e-7 を超えた試行は棄却する。
- V5 の近傍場は界面の上下を離して標本化し、平均を探索用の応力に使う。界面の応力連続性を要求するものではない。面変更後は新しい境界値問題を独立に解く。診断運転は合力不合格の場も調べるが、その試行の履歴を採用しない。
- V6 は PR #16 の判定器を `9507f0750f857eec8f7f611ed6bd752106b02716` から再利用した。参照比較は元の二手法の値からの相対距離と、事前固定の 5% 範囲への包含を併記する。判定上の確定 Fs を与えるには連続した受理履歴、独立限界診断、離散・増分収束の証拠が必要。
- RPFEM は同じ地形・元材料値の P01N〜P04N を比較対象とした。Davis 等価関連流れ則を使う剛塑性計算のため、その上下限は DD-BEM の上下限ではない。図は上界運動学解のうち、辺上で積分した接線速度ジャンプが上位10%の内部辺と V1 のすべり線を重ねたもの。要素内散逸の分布はこの図に含めていない。出所と SHA256 は [provenance.json](rpfem-reference/provenance.json) に保存した。
