# PR #14 統合前後の Dense 回帰

比較元は P10〜P18 統合版 `d24851de5384913a25d48e05450a103acbeb3cc6`。PR #14 の `cd77c87b542a4f497d05fcc657046e266ab3b456` を取り込んだマージコミットは `733c40e2ca8d4a63a59ec4b0e678495a718cbcac`。実行環境は Linux、Python 3.14.8、NumPy 2.5.5、SciPy 1.18.1、OpenBLAS 1スレッド。

同じ計測コードで両方のソルバーを別プロセスで実行した。Dense を明示指定した非排水拘束柱に −10、−25、−18 kPa の軸荷重を順次与えた。全3増分の全水圧自由度、端面平均沈下、受理済みの応力・全ひずみ・塑性ひずみの各成分、相当塑性ひずみ、履歴ステップとも最大絶対差はゼロ。最大荷重で相当塑性ひずみは 0.0004685764 に達し、除荷後も保持された。独立軸方向平衡解との比較と、最大荷重からの3種類の排水条件による強度試行も実行した。

[実測履歴と独立解との誤差](history.json) ／ [差分と両出力のSHA-256](comparison.json)

## 再現

検証ブランチのルートで次を実行する。両方で同じ Python 環境を使う。

```bash
tmp=$(mktemp -d)
git worktree add --detach "$tmp/before" d24851de5384913a25d48e05450a103acbeb3cc6
git worktree add --detach "$tmp/after" 733c40e2ca8d4a63a59ec4b0e678495a718cbcac
v="$PWD/validation/elastoplastic/P10_P18"
export OPENBLAS_NUM_THREADS=1
for rev in before after; do
  PYTHONPATH="$tmp/$rev/source/elastic_bem_unified" python "$v/compare_dense.py" capture "$tmp/$rev.json"
done
PYTHONPATH="$tmp/after/source/elastic_bem_unified" python "$v/compare_dense.py" compare "$tmp/before.json" "$tmp/after.json" "$tmp/comparison.json"
```

マージ後に既存の `check.py` も再実行した。拘束柱、空間塑性試験体、Terzaghi・Mandelの初回増分と境界細分化を含む出力が、統合版の[保存済み統合試験結果](../report.json)とバイト単位で一致した。
