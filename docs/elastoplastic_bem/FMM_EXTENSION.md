# Chebyshev FMM拡張設計
既存 operators.py Dense/FMM, tree.py InteractionPlan/Chebyshev, material.py kernels/gradients を再利用。現行のツリーは境界要素と場節点を前提とするため、任意の内部target/支持セルsourceへそのまま流用しない。sourceとtargetの別ツリーまたは共通木の異種集合、支持全体の保守的包絡（曲面Bernstein等）、near/farの排他的分割を実装。
重力の3D境界化核は (x−ξ)·n U(x,ξ)/2。評価点依存因子は x·n と −ξ·n に分解しsource moment/target係数にする。2D対数補正と面積項も保持。塑性変位核は E*:p_m (r·n)/(m+1)。セル中心多項式から評価点基準の同次項へ展開し、係数をsource/target可分な有限項に分解するか直接補間する。座標原点の桁落ちに注意。次数毎に密行列参照。応力は正則化・局所項を含む別作用として検証し、遠方のみFMM化。自己/近接は直接面積分、Duffy/DE、必要に応じて解析項。
P2M→M2M→M2L→L2L→L2P＋P2Pを計数。材料核・次元・次数・支持幾何・target種別・精度をキャッシュキーに含める。境界条件/材料変更時はAを更新、支持変更時はQ/L/Rと関連木だけ更新。密行列を隠れて構築しない。near/far二重計上なし。直接fallbackを明示し速度比較に含める。
FMMは線形作用であり、塑性構成則を遠方近似するわけではない。反復中の近似誤差を物理残差と混同しない。最終点は高精度dense/直接サンプルと独立残差で検査。内側A解の誤差、積分誤差、FMM誤差、外側非線形誤差、離散化誤差を分離。可変内側精度ならFGMRES等を検討。固定線形GMRESの前提を破らない。
auto選択は組立・反復・内点・状態数・キャッシュ/RSSを含む実測予測で更新。小規模denseを維持。KIFMM/H/ACAはChebyshevのボトルネックを実測後に比較する別候補。

## 水圧連成
Laplace、修正Helmholtz、Biotの核を独立検証後にChebyshev FMMへ接続。修正Helmholtzの無次元遮蔽長と時間刻みをキャッシュキーに含める。非定常源の体積→面積変換はKelvin同次性を流用しない。全流体領域の内部状態が必要な分離法と、連成基本解の次元縮減を同精度・全時間で比較。詳細は HYDRO_COUPLING.md。
