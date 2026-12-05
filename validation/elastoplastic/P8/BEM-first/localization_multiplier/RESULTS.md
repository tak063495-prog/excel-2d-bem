# PR15 初回試行

最新P8の278d665にPR15の計画を重ね、L0・L1を先行実装して保存済み受理履歴を診断した。材料と荷重経路は元の入力を用いた。

| 対象 | 受理増分 | 塑性点×増分 | 連続体接線を計算 | 重根等で未判定 | 最小固有値 sym(Q/E) |
|---|---:|---:|---:|---:|---:|
| Case1-corrected-L5 | 5 | 11 | 11 | 0 | -0.0109748 |
| Case2-corrected-L5 | 5 | 6 | 6 | 0 | -0.0738857 |
| Case3-corrected-L5 | 5 | 18 | 12 | 6 | -0.00369728 |
| Case3-fixed-L4-corrected | 5 | 14 | 8 | 6 | -0.00369728 |
| Case4-corrected-L5 | 6 | 5 | 5 | 0 | -0.0610573 |
| cylinder32-band | 4 | 800 | 800 | 0 | -3.33067e-16 |

接線は3Dの物理せん断表記で構築し、音響テンソルは平面ひずみの面内法線で評価した。0〜πの180方向を走査し、各指標の局所極小を精密化した。連続体接線とBackward Eulerアルゴリズム接線を別々に保存した。

表の連続体指標は受理増分の活性面を固定した条件付き診断である。各法線・偏極方向の負荷可容性の網羅確認は残る。重根・特異行列では未判定とする。負の指標だけでCase3の非収束原因やFsを確定できない。

L0では凹角に最も近い共有辺6本の両側を3距離で評価し、5荷重段階をvirginから独立再生した。最終段階の最小距離での最大正規化traction差は0.00721%。距離を10分の1にすると差もほぼ10分の1になった。同じ36点の構成整合誤差は最大24.79%。

![条件付き音響指標と人工界面の応力](diagnostics.png)

弾性音響テンソルの解析値、関連・非関連単一面の微小増分、回転不変性、重根保護、既存の源積分・細分・混在次数回帰を確認した。全体BEMの再平衡、失敗直前の試行、L2の関連・硬化対照、L3の乗数求解、L4の過剰選点は未実施。この初回試行ではP8未達を維持する。

[再集計結果](report.json) · [静的レビュー](static_review.json) · [入力とソース](provenance.json)

再現する場合はリポジトリのルートで既存Python環境を使い、localization_diagnostics.py --folder 対象ディレクトリを実行する。界面はlocalization_interfaces.py --prepareで点を固定し、probe_case_corners.py --case 3 --input validation/elastoplastic/P8/BEM-first/refinement/Case3-corrected-L5 --out 新しい出力先 --frozen-points validation/elastoplastic/P8/BEM-first/localization_multiplier/L0/interface_points.jsonで独立再生する。保存済みinterface_fieldsに対してlocalization_interfaces.py、最後にsummarize_localization.pyで再集計する。

Staberらの本文の式22・31・37と仮定H2・H3を確認した。非関連MCの非対称接線と多面の方向可容性には追加の導出・検証が必要。[本文](https://matperso.minesparis.psl.eu/Donnees/data15/1537-staber21.pdf)
非関連流れのメッシュ依存性についてはSabet・de Borstの本文を参照した。本試行からCase3の原因を特定するには追加の対照実験が必要。[本文](https://eprints.whiterose.ac.uk/id/eprint/148931/1/ShearLayer.pdf)
