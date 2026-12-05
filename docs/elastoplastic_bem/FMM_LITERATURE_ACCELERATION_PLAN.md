# F5–F19: 文献に基づくFMM・階層逆作用の高速化追補
2026-12-05 ユーザー指示。基準 cd77c87b542a4f497d05fcc657046e266ab3b456。PR14のF0–F4を保全し、未完了のL matrix-free化と大規模総求解を優先。P0–P7既存回帰、PR12/15/17の精度・履歴を保全。FEM新規開発は対象外。実装/計測未実施の研究計画。論文の報告倍率を本BEMの達成値として使わない。

## 0. 実測根拠
F0総時間旧→改善FMM 0.82→0.72、4.24→2.67、9.93→7.01秒（Dense 0.61/1.83/5.04秒）。全nearの3ケースで12.9–36.9%短縮。F1境界作用単体、192/384/768 DOF: 改善FMM 6.291/41.968/226.788 ms、Dense 0.010/0.039/0.155 ms。旧FMM比1/8.67/2.49倍、最大作用誤差6.28e-9。384/768のキャッシュ容量127.875 MiBで改善後3069ヒット。Denseとの逆転未確認。Lの直接組立は高速化済みだが行列自体が残存。局所block Jvは既実装で再実装不要。基準と最新コードを同じ依存環境で再現。NumPy 2.5.5の既知線探索停止を保存し、2.3.5の回帰と区別。

## 1. 先行研究と適用契約
公開本文/要旨に基づく候補。導入前に原文の書誌、適用核、誤差定義、分離条件、ハードウェア、setup/solve範囲を確認する。
- Fong & Darve (2009), The black-box fast multipole method, https://doi.org/10.1016/j.jcp.2009.08.031 : Chebyshev補間とM2L低ランク化。
- Messner, Bramas, Coulaud & Darve (2012), Optimized M2L kernels for the Chebyshev interpolation based FMM, https://arxiv.org/abs/1210.7292 : 共通/個別基底、対称性、BLASグループ化。
- Kailasa, Betcke & El Kazdadi (2026), M2L Translation Operators for Kernel-Independent Fast Multipole Methods on Modern Architectures, https://doi.org/10.1145/3820372 : randomized圧縮/BLASとFFTの比較。固定幾何の繰返しでsetup償却を評価。
- Ho & Greengard (2012), A fast direct solver for structured linear systems by recursive skeletonization, https://arxiv.org/abs/1110.3105 : 多数右辺に対する階層分解・逆作用。
- Ying, Biros & Zorin (2004), A kernel-independent adaptive fast multipole algorithm in two and three dimensions, https://doi.org/10.1016/j.jcp.2003.11.021 : 等価面/検査面KIFMM。Chebyshevとの同精度比較。
- Yesypenko, Chen & Martinsson (2025), A simplified fast multipole method based on strong recursive skeletonization, https://doi.org/10.1016/j.jcp.2024.113707 : 近隣リスト中心の階層ID。Laplace/Helmholtzから弾性/微分核への適用条件を追加検証。
- Xiao (2015), kernel-independent elastodynamic BEM, https://doi.org/10.1108/EC-07-2014-0145 : 関連する積分作用の等価密度/核の共通化を参考にする。
- Wang et al. (2026), multi-domain preconditioner for FMM-BEM elasticity, https://doi.org/10.1016/j.cma.2026.119035 : 接着界面を共有するleafの連結前処理。非対称MCへの一般保証はない。
- ExaFMM-t, https://github.com/exafmm/exafmm-t : 3D Laplace/Helmholtz/修正Helmholtzの外部比較候補。Kelvin/塑性/Biotを標準対応と仮定しない。ライセンス/Windows/Linux/依存/倍精度を確認し、本番必須依存にはしない。
- Eisenstat & Walker (1996), https://doi.org/10.1137/0917003 : inexact Newtonの内側精度制御。最終認証を緩めない。
- Ciardo et al., https://doi.org/10.1002/nme.6520 : 非線形BEMの階層圧縮とblock前処理。局所化面の定式化は別課題。

## 2. 優先実装（F5–F10）
### F5: M2L低ランク圧縮
tree.py/operators.py/source_tree.py/source_fmm.py の翻訳キー、ブロック形状、実near/far分布、スカラー/テンソル成分別ランク、分離比、キャッシュ容量とmissを計測。K=UΣV^Tの切断SVD（Σを片側に吸収）→ランダム化range finder/oversampling/power iteration→必要ならRRQR/ID。再現可能な乱数seed、圧縮前後のspectral/Frobenius誤差、独立ベクトル・全作用誤差を記録。絶対/相対尺度を核別に固定。小行列、rank>=min(m,n)/2、過大構築費なら非圧縮へ戻す（閾値は実測校正）。3D p^3、2D p^2のスカラー点数と実テンソルブロックの寸法を区別。2D p4/6/8/10、3D p3/4/6/8を候補とし、実装許容範囲でのみ試験。ランクは精度から決定し固定値40等を保証値としない。
### F6: 翻訳共通基底・対称性
K_delta≈U C_delta V^Tを個別SVDと比較。共有基底の構築費/最大誤差/キャッシュbytesと破棄率。等サイズ/同レベルと異サイズ/dual-treeを区別。相対位置、材料、次元、次数、核、微分次数、遮蔽長、精度をキーに含める。弾性テンソル・法線・微分成分の回転/反射/符号・2D対数のスケーリング補正を導出・検証。スカラーの対称性をテンソルへ無条件流用しない。圧縮基底の共有で誤差増大なら個別作用へfallback。
### F7: バッチGEMM・固定plan
翻訳キーでfar edgeをgroup化、source momentをcontiguous gather、GEMMまたは低rank積を一括、targetごとにsegmented reduction。Python loopと重複コピーを削減。M2M/L2Lもレベル/子位置別にbatch化。P2M/P2Pは固定CSR/packed blockの実測比較。同一targetへの競合、順序/丸め、複数RHS、空リスト、混在レベル、all-nearを回帰。バッチサイズ・メモリ上限を設定し、全far巨大配列を作らない。SVDのみ、batchのみ、共通基底のみ、組合せを独立比較。
### F8: コンパイル実行
NumPy batchを基準に、Numba等のJIT（依存互換性確認）、必要ならC++/OpenMPを別opt-inで比較。Tree/interaction traversal/gather-scatter/near kernelsを優先。初回JIT/コンパイル、転送、スレッド競合、cold/warmを全時間に含める。Windows/Linux両方、固定バージョン、必須依存を無承認追加しない。浮動小数fast-mathは独立精度が確かめられるまでOFF。
### F9: 密行列Lの階層作用化
現在の直接L組立を参照に、境界u/t→内点ひずみ/応力の矩形作用をFMM/H²/IDで比較。共通幾何・tree、可能なsource moment再利用。Q/R/重力/境界と複数target種別を共通planで処理し、異なるkernel/密度は数学的に同等な場合だけ共有。微分の誤差増幅、uref正則化、自由項/局所-P、自己/DE近接、曲面、多材料界面を厳密維持。直接nearとfar排他、全基底/ランダム作用/製造場/独立点をDense Lと照合。Lを密に裏で構築しない。LのFMM化が遅い規模ではDense/block compressionを選択。
### F10: 内側逆作用の前処理
A^-1の反復数/作用回数/独立真残差を計測。leaf block Jacobi→接着界面連結block→near-field ILU→SPAI/粗い階層近似を比較。境界未知u/t混在のスケーリング、界面拘束/零空間、強い材料コントラスト、非対称接線を保持。GMRES/FGMRES（可変前処理の場合）を使用、CGはSPD証明がある場合だけ。反復途中で作用自体を変える場合はinexact Krylovとして別検証し真残差を再計算。固定Aの因子・前処理の再利用、SRM強度のみ変更時の不変性、支持変更で必要部分のみ再構築を監査。

## 3. 固定作用素の高速逆作用（F11–F12）
### F11: H-matrix + ACA・近似LU（F5–F10と並行可能、優先S）
AまたはBを幾何クラスタ木でblock partition、近傍dense/遠方ACA/ID。kernel blockを必要時評価、全denseからの圧縮を大規模既定にしない。行列成分の異種単位と界面自由度をスケール。非対称pivot/安定なblock factorization、rank growth/recompression、許容誤差、メモリ上限、失敗fallbackを検証。H-LUは近似逆として単独/GMRES前処理＋残差補正を比較。Dense LUを公平な最有力参照（再利用済み）とする。setup + n_rhs*solve + certificationで償却回数を測る。条件悪化時は真残差・解の前進誤差を独立測定。rank/condition/pivot/fill-in/RSS/反復数を保存。
### F12: Recursive Skeletonization・HSS/H²
proxy surface + ID/strong admissibilityでnear/far、Schur補完、再圧縮、非対称row/column skeletonを比較。境界と内部支持が混在する場合の次元・ランク増大を調査。A/Bの非対称性、界面/混合BC/零空間を保持。近似直接解法の独立真残差、反復修正、複数RHS、因子build費を比較。F11の測定を根拠に採用判断し、成功を仮定しない。A^-1/B^-1は明示逆行列を生成しない。

## 4. 比較バックエンド（F13–F15）
F13 等価面KIFMM: Chebyshevと同じ核/近接処理/許容値、同精度rank/点数比較。等価面と検査面、疑似逆の条件数、2D対数/3D Kelvin/微分/曲面/異材を独立検証。3Dスカラーの表面点数だけから速度優位を結論しない。
F14 strong recursive skeletonization型簡略FMM: Laplace製造例を先行、近隣リスト、ID/圧縮精度、適応tree、GPU適合性を比較。189/27等の典型リスト長を演算量倍率と見なさない。弾性/塑性/Biotへの拡張は別gate。
F15 ExaFMM-t等: 3D Laplace・修正Helmholtzを独立Denseと比較し、定常/非定常流体源、法線微分/勾配、複数RHS、dt変化、近接直接積分を検証。実際のBEM面積分へのsource momentと法線荷重、自己項を接続。外部ライブラリの対象外核は拒否。FFT型M2Lもsetup/適用/メモリの別比較候補。

## 5. 統合と性能認証（F16–F19）
F16 PR15塑性乗数・6面相補条件との統合。検証済みコミットのみ別worktreeへ接続。固定弾性消去 S=L A^-1 Q+R、混合乗数/応力回転、稜/頂点/重根fallback、同一受理履歴・全局所条件を維持。未知数削減率を速度と混同しない。独立全Case/円筒の受理prefixで比較。
F17 水圧連成: P10–P18統合の検証済み範囲を使用。固定 B y=b+Qp P, S_p=L B^-1 Qp+R。Laplace→修正Helmholtz→Biot核を段階検証。BE時間刻み、S,alpha,k,C,境界種別、支持/幾何によるcache invalidation。全ひずみと有効応力/塑性源の局所項、独立増分・累積質量保存、履歴commit/rollbackを保持。直接Biotの現状の体積積分は別途境界積分化検証が必要であり、FMM化だけで純境界化とは呼ばない。既存validation/p10-p18-pr14-denseを再回帰。P17/P18/P19の全体合格を先取りしない。
F18 GPU: CPU batch/JITの優位を確認後、FP64 batched GEMM/near作用、device-resident tree/moment、転送・初期化・メモリ・複数GPUの負荷を計測。CUDA/ROCm等は別backend、FP32/混合精度は独立残差/反復修正・最終FP64認証が成立するまで既定にしない。CPU Dense/最適CPU FMMとの公平な比較。
F19 全時間・RSS・auto: F0–F4を維持。境界DOF 192/384/768/1536/3072/6144/8192/16384、状態点128/256/384/768/1536/3072/4096/8192/16384を候補として独立/組合せ掃引（安全な予算内のみ、全直積を必須としない）。荷重増分数/活性割合1/5/20/100%/逆作用回数、2D/3D/異材/近接偏在/曲線/水理を別記。作用単体、setup、全履歴、直接認証、後処理、peak RSSを区分。独立プロセスwarmup+3回以上、BLAS1と実用スレッドを分離。Dense LU再利用、既存/改善FMM、H-LU、KIFMMを同一入力/精度で比較。Denseが予算外ならSKIPPED_BUDGET、サンプル比較の限界を明記。大規模直接認証は既存メモリ安全上限を保持し、必要なら独立ブロック積分方式を検証（全点確認を勝手にサンプルへ変更しない）。
F4のauto採用条件（連続2規模以上で総時間1.2倍以上かつメモリ改善、独立精度）を維持。Dense/FMM/H-LU/混合の選択は校正外で明示指定、安全側fallback。速度不足は未採用、機能PASSと別。既存strict境界/構成/局所1e-8、合力1e-7、質量1e-7、FMM作用1e-5、同一離散根1e-6、滑らかJv1e-5を維持。PR17の用途別基準は承認済みプロファイルに従い、未承認の残差緩和は採用しない。

## 6. 実行順・成果物
F5/F7とF10/F11は独立worktreeで並行、F6/F8/F9はプロファイル順、F12–F15は採用候補の比較、F16/F17は個別gate通過後、F18はCPU基準後、F19で統合判定。各段階で効果が小さい場合も記録し、全候補を実装すること自体を合格条件にしない。validation/elastoplastic/FMM_PERFORMANCE/F5..F19/ に入力、SHA、原文の適用条件、数式/符号導出、report.json、RESULTS.md、raw_timings.csv、rank/cache/near-far/iteration/precision/RSS/履歴、失敗、回帰後レビューを保存。P0–P7と現行mainを変更せずPR14 Draftを維持し、数値検証・レビュー後に個別マージ判断。
