# 曲線円筒の因子分離試行

既定strict残差・材料・負荷経路を維持した。全試行はP0曲線塑性源の研究用Dense実装であり、P8認証・本番採用・mainマージを意味しない。

同じ二次曲線幾何・同じ円周16分割で、半径20/24/28層の塑性域側に16/20/24層を配置した。境界を24層側のものに固定すると、3試行とも5/7.5kPaは受理したが9kPaで独立合力1.08e-6前後となり棄却した。境界の対称辺だけを全半径界面の和集合・各区間3分割にしても1.06–1.08e-6で、対称辺の細分化だけでは解消しなかった。棄却候補は履歴に追加していない。

次に24層の塑性源を完全に固定し、既存の円弧二次パネルを2/4/8分割する。子パネルの節点は親曲線上から取り、真円へ投影していない。面積差と親パネルへの距離を検査した。これは幾何近似の変更と境界の離散化誤差を区別するための試行である。

| 境界の円弧細分 | 境界未知数 | 9kPaの合力残差 | 結果 |
|---|---:|---:|---|
| 元の1分割 | 1008 | 1.07569e-6 | 棄却 |
| 2分割 | 1200 | 1.60490e-7 | 棄却 |
| 4分割 | 1584 | 1.40251e-8 | 全4増分・独立大増分を受理 |

4分割の累積散逸は0.00076288713941698、理論値0.00077508805883580に対する相対誤差1.57413%。塑性域半径1.2、理論値1.19566375906に対する誤差0.362664%。独立の5→10kPa大増分との仕事差は3.14e-12。保存された全応力・塑性ひずみから面積を用いて仕事を再計算した。

単一レベルでの散逸・塑性半径・合力はv3目標内となった。面積重み付き場の誤差、積分感度、半径/円周/幾何の3段階収束と独立点診断は別の証拠であり、ここからPASSを推定しない。追加試行の結果は完了後に別記録として追加する。

最終物理認証のバッチ化は実際の保存塑性ひずみから新しく源を積分する。組立行列は再使用しない。一般のスカラー境界積分との比較、近境界点、源の内外判定、界面側の明示要求、既存最終塑性状態のstrict再認証を回帰した。圧力補正の独立バッチ評価も元の適応積分と比較した。どちらも既定許容誤差を緩和しない。

中断した旧試行は元の受理状態・物理認証・入力・実行時ソースを保存した上で再開した。再開後のprefix一致を検査しており、中断前を含む総性能の改善値は主張していない。

主な再現コマンド:

```powershell
python validation/elastoplastic/P8/BEM-first/curved_actual_sources.py
python validation/elastoplastic/P8/BEM-first/verify_curved_boundary_batch.py
python validation/elastoplastic/P8/BEM-first/curved_pressure_batch.py
python validation/elastoplastic/P8/BEM-first/verify_curved_batch_restore.py
python validation/elastoplastic/P8/BEM-first/verify_curved_radial_study.py
python validation/elastoplastic/P8/BEM-first/verify_curved_boundary_study.py
python validation/elastoplastic/P8/BEM-first/recount_curved_work.py --folder C3/nonlinear_a16_r24_band20_fixed_boundary_arc4
```
