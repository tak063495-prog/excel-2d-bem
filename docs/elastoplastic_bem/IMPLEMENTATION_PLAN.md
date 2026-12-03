# 実装順序（Phase gate）
P0 既存監査。現行モジュールの符号、自由度、境界条件、精度、FMM遠方ペア、Windows環境を確認。既存回帰結果を固定。
P1 重力。material.pyへ任意のgamma/方向（gamma=0互換）、model.pyへ既知荷重ベクトル、precision.pyへ重力内点項。2D/3D一定密度、外周・接着界面、座標平行移動、合力釣合い。まずdense、独立体積積分・製造解で合格。
P2 塑性源積分のみ。新規 elasticbem/plastic_support.py, plastic_integrals.py（提案名）。有限閉支持セルのm0→m1→m2、多項式変換、面の向き、自己項/有限部分、内点変位・ひずみ・応力。まず2D平面ひずみ、次に3D、平面応力。体積参照と比較し全点位置の自己項を解決。構成則はまだ接続しない。
P3 material point。新規 constitutive_mc.py。3D exact MC multi-surface return、consistent/generalized tangent、2D平面ひずみ、平面応力。引張cutoffは別試験。非関連流れ・重根・稜/頂点。独立な主応力空間active set列挙をオラクルにする。受理/棄却/再開で履歴不変。
P4 dense弾塑性連成。固定支持セルで全境界未知＋塑性状態の参照解を作る。elastic/plastic混在、多領域共有未知、増分、線形弾性退化。境界・内点残差・塑性整合・反力を確認。新規モジュール elastoplastic.py / history.py（提案名）。旧JSON/旧APIの既定は弾性。
P5 固定弾性消去。model.pyのbuild/decode/apply/preを再利用できる線形作用APIに整理（既存solve_modelの外部仕様維持）。全連成解と縮約解の同値比較。LU再利用→matrix-free A^{-1}→Jv/半滑らかNewton。非線形反復内で履歴コミット禁止。内点写像の局所項を保持。非対称接線にCGを使わない。
P6 適応支持。初期粗い監視点＋誤差指標、塑性支持セル生成・細分化。点単位の降伏監視だけでは見逃すため独立高密度監視/上限推定を追加。過去に塑性化した点の履歴は除荷でも保持。新点の履歴は受理済み荷重履歴再生または検証済み投影（誤差と散逸監査）。再メッシュ後は同荷重で再平衡。剛完全塑性の局所化依存は報告。
P7 FMM拡張。FMM_EXTENSIONに従い既知重力→塑性変位作用→塑性応力作用→縮約A^{-1}連携の順。dense比較を各作用ごとに行い、非線形全時間の速度優位を測る。自動切替は実測校正後。
P8 ベンチマーク/SRM。自重柱、円孔/厚肉円筒、帯基礎、複数材料斜面。既存Case1〜4の正確な入力・論文・参照Fsを別途取得して固定（推測で作らない）。3Dは円形基礎・弾塑性混在まで。FOS判定は荷重枝追跡・変位/塑性機構・残差・増分/離散化収束を併記。非収束は未判定。
P9 release gate。独立参照、全回帰、Windows/Linux再現、速度/メモリ、未解決課題。半無限/接触/軟化/大変形/VBAは対象外。圧密はP10以降の独立gate。mainへのマージは別承認。
## 入出力
regions[].materialに model: elastic|mohr_coulomb, gamma, c, phi_deg, psi_deg, optional tensile_strength を提案。既定elastic、gamma=0。モデルレベルgravity_direction, load_steps, nonlinear controls。入力妥当性と単位を検証し、未実装組合せは明示拒否。NPZに受理済み塑性ひずみ・支持セル・荷重履歴・版番号、JSONに収束/失敗理由・誤差/性能、VTK/CSVに塑性領域と応力。旧フォーマット読み込み維持。

## 後続工程
P10〜P19は HYDRO_COUPLING.md に定義。P9合格または同等の先行PR実装・証拠の照合を必須とし、既存機能を再実装しない。P19を水圧連成release gateとする。P0〜P9の乾燥/純力学機能は引き続き独立に使用可能。

## P8 Case 1–4 追補（2026-12-04）
確定入力・原論文・参照Fsは [SRM_CASES_1_4.md](SRM_CASES_1_4.md) と [srm_cases_1_4.json](srm_cases_1_4.json) を参照。以前の入力取得待ち記述はこの追補に置き換える。Case1のFs<1、非関連流れ、同一履歴、静的BEMと動的eSPFEMの違いに注意。
