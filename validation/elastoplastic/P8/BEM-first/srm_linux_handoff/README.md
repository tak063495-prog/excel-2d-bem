# Linuxへの斜面SRM引き継ぎ

ユーザー指定の分担：**Linux側は斜面SRM（PR #15）、元のPCは厚肉円筒（PR #12）**。

**別PCでは既にSRM作業を開始しているため、この追加スナップショットは参照用である。稼働中のSRMブランチへ丸ごとmergeせず、進んだ受理履歴をこの再開点へ戻さない。**

- SRM元ブランチ：`feature/p8-localization-multiplier`（PR #15）。実作業はLinux側の担当ブランチを継続する。
- この参照スナップショット：`handoff/p8-srm-linux-20261205`。元のPCからSRM作業ブランチへ追加pushしない。
- 厚肉円筒ブランチ：`feature/p8-benchmarks-srm`。Linux側では円筒の計算・結果を変更しない。
- 基準：PR #17 v3と、そのSRM部分が参照するPR #16 v2。
- **全CaseのFsは未確定。Draft維持。mainマージ・issue close・P9移行なし。**

## 保存した再開点

| 対象 | 最後の釣合いF（Fsではない） | 元の試行ラウンド | Linuxでの作業 |
|---|---:|---|---|
| Case1 | 0.6296875000 | 12試行完了・UNDETERMINED | 次の改善実験を設計する。完了したラウンドを再実行しない |
| Case2 | 1.375 | 10/12試行完了 | 残り2試行。次の目標F=1.4 |
| Case4 | 2.325 | 10/12試行完了 | 残り2試行。次の目標F=2.35 |
| Case3相補条件の連続枝 | 0.9957900438 | 追加12試行完了、7点受理 | 保存結果の検討・空間精度改善 |
| Case3の活性面先読み方向 | 親0.9452099656 | 48候補のみの対照は未達。先読み有りの試行は移管で中断 | 同じ親から先読み有りの試行だけを再開 |

進行中だった試行の内部反復メモリは転送しない。**指紋を確認した最後の受理済み親状態から再試行する**。移管中断を非収束・崩壊・Fsの根拠としない。`manifest.json`の`HANDOFF_PENDING`と`COMPLETE_UNDETERMINED`を区別する。

チェックポイントには入力・全受理履歴・元のseed・成功/失敗履歴・実行時ソース・ログを含む。`verify_handoff.py`はLF正規化SHA256、モデル/状態の指紋、履歴接続、保存されたstrict認証、基準ファイルを検査する。実際の再開時には`solver.restore`で全保存履歴を新しく物理認証する。

## Linuxでの開始手順

Python 3.13を用意する。`requirements-linux.txt`は元のWindows実測環境のパッケージ版を固定したもの。Linuxでの実行認証はこれから行う。Excel・Windows DLL・GUIは不要。

```bash
git clone --depth 1 --single-branch --branch handoff/p8-srm-linux-20261205 https://github.com/tak063495-prog/excel-2d-bem.git excel-2d-bem-srm-reference
cd excel-2d-bem-srm-reference
python3.13 -m venv .venv-srm
source .venv-srm/bin/activate
python -m pip install -r validation/elastoplastic/P8/BEM-first/srm_linux_handoff/requirements-linux.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg

python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/verify_handoff.py
python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/runner.py --list
python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/verify_resume.py --out srm-linux-evidence/resume
python validation/elastoplastic/P8/BEM-first/verify_warm_complementarity.py --out srm-linux-evidence/material-oracles
python validation/elastoplastic/P8/BEM-first/verify_branch_probed_strength.py --out srm-linux-evidence/branch-oracle
```

上の3出力先は新規にする。既存なら上書きを拒否する。保存状態の復元と独立柱の理論解による再開スモークテストはWindows側でPASSしている。Linux側でも実行し、失敗したら先へ進めず記録する。

既存の判定器回帰は別worktreeで実行し、元の保存回帰を上書きしない。

```bash
git worktree add --detach ../srm-linux-contract-checks HEAD
(
  cd ../srm-linux-contract-checks
  python validation/elastoplastic/P8/BEM-first/verify_srm_acceptance_v2.py
  python validation/elastoplastic/acceptance_v3/verify_acceptance.py
)
```

## 未完了試行の再開

初期は順次実行する。各コマンドは新しい出力先へ保存し、移管元の履歴を上書きしない。Case2/4は通常解法を先に試し、同じ親・同じ目標の相補条件試行へ進む元の手順を保持する。Case3では完了した48候補だけの対照を繰り返さない。

```bash
python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/runner.py --job case2 --out srm-linux-results/case2-round1
python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/runner.py --job case4 --out srm-linux-results/case4-round1
python validation/elastoplastic/P8/BEM-first/srm_linux_handoff/runner.py --job branch_probes --out srm-linux-results/case3-branch-probes
```

本計算は長時間になり得る。並行化する場合は物理パラメータを変えず、CPU/RAMとBLASスレッド数を確認する。ラウンドの完了はP8/SRMの合格を意味しない。

## 読むべき結果と次の検討

1. [Linux側への作業指示](TASK_FOR_LINUX.md)。数値基準と変更範囲を先に確認する。
2. [L1〜L4の完了済み試行](../localization_multiplier/L1_L4_RESULTS.md)。L4の比率2/3は元の厳密な根を満たさず未達。
3. [Case3の全体方向微分・探索窓の原因検証](../srm_acceptance_v2/branch_trials/GLOBAL_DIRECTION_RESULTS.md)。通常解法の停止を物理解の不存在と扱わない。
4. [一様細分と相補条件](../srm_acceptance_v2/branch_trials/EXPLORATION_RESULTS.md)。一様576支持では同一50点の基準経路最大が28.21%→4.21%だが、Fsは未確定。

Case3の延長枝は全19段階の独立50点監査で最大187.01%、直接降伏超過62.06%。領域内27点でも最大23.24%、最大指標の段階で19点が1%を超えた。点数を面積率と同一視しない。v3では1%最大は診断項目だが、これを未検討のまま「支配的違反なし」にしてはならない。

局所returnから乗数を初期化するwarm startは柱の理論解には一致したが、実Case3の同じ目標では120評価で根未達。既定のゼロ初期化を変更していない。新しい手法を良好な単一例だけで採用しない。

成果はSRMブランチへ保存し、各段階で回帰・再静的レビューを記録する。共通ソルバーの変更は別コミットに分離し、円筒側への影響をレビューしてから統合する。元のPCが更新中のPR #12へ直接pushしない。
