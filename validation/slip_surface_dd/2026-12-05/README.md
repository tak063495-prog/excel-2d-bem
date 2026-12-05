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
python "$v/run_v4_refinement.py"             2>&1 | tee "$v/v4-refinement.log"
python "$v/plot_v4.py"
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

## 斜面の結果

| Case | V1 探索比（外周・探索 0.5 m） | eSPFEM 差 | FEM 差 | 事前固定の 5% 範囲 | V6 |
|---|---:|---:|---:|---:|---|
| 1 | 0.756724 | +11.28% | +9.67% | 0.646–0.7245 | UNDETERMINED |
| 2 | 1.529915 | +17.69% | +12.49% | 1.235–1.428 | UNDETERMINED |
| 3 | 1.274882 | +8.04% | +6.24% | 1.121–1.260 | UNDETERMINED |
| 4 | 2.611719 | +15.05% | +14.55% | 2.1565–2.394 | UNDETERMINED |

探索格子を 0.5 m に固定して外周を 0.25 m まで細分化すると、V1 の全体鉛直・水平合力比は 8.74e-8 に下がった。比は 0.757686 / 1.532386 / 1.274898 / 2.615514 で、過大側の傾向が残った。区間への一致と独立合力は異なる判定となる。

V4 の長さ 1 m 以下の界面分割では、斜面の初回試行の領域別合力比の最大値は Case 順に 4.80e-5 / 9.17e-5 / 2.82e-6 / 9.17e-5。V5 では Case 1・2・4 は1節点すべって同じ面に戻り、Case 3 は27節点がすべる2面を巡回した。V6 の確定 Fs は全て null。

V1 のすべり線は [v1-slope-lines.svg](v1-slope-lines.svg)、V2 の帯荷重候補は [v2-footing-line.svg](v2-footing-line.svg)、V4 の解析ブロックは [v4-block-strength.svg](v4-block-strength.svg)、V5 の再探索線は [v5-redistributed-lines.svg](v5-redistributed-lines.svg)。RPFEM の上位辺と V1 候補線の加重平均距離は、Case 順に 0.26 / 0.11 / 2.55 / 0.09 m だった。Case 3 の機構差と独立合力の未達は優先して点検する。次の比較軸は、すべり面端の局所細分化、別初期面からの探索、界面を挿入した状態での独立荷重・変位限界の追跡とする。

Case 3 の初回試行（F=0.7）で面と強度を固定したままパネル長を 1 / 0.5 / 0.25 m とした。最大独立合力比は 2.82e-6 / 1.00e-6 / 3.88e-7、すべり節点数は各分割で増加した。0.25 m でも 1e-7 を超えたため、受理履歴は得られていない。[独立細分化結果](v4-refinement.json)

P0 の既存回帰は4/4、P1 の重力回帰は18/18、P7 の個別 FMM 作用回帰は22/22。新規の探索単体試験は2/2、界面単体試験は7/7、PR #16 の判定器は記録52/52件と追加の入力・履歴ガードを通過した。V6 の斜面の判定はこのコード回帰とは別に扱う。
