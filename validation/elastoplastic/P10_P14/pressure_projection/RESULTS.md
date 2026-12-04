# 圧力履歴の保存修正後の回帰

2026-12-05 の合格基準 v3 を適用した。Python 実装は `cacfbd3d524959f03bf677431f1b3e10f335b41d`。P10 は既存の合格を維持し、P11 は追加10症例により合格。P12〜P14 は未認証。合計89件の個別回帰が通過した。詳細は [regression.json](regression.json) と [diagnostics.json](diagnostics.json) を参照。

|工程|観測結果|
|---|---|
|P11|2D・3D の異材接着柱に静水圧または定常浸透を与えた。対称性に基づく独立一次元二次 FEM と、BEM の沈下・全応力・有効応力を照合した。2D で境界と履歴支持の分割を独立に変更。|
|P12|片面排水で初期圧力が不連続な問題を連続時間の級数解と比較した。8分割・64ステップで圧力相対誤差 0.785%、累積排水量相対誤差 0.348%。スプライン圧力履歴と境界流量による累積相対質量残差は 8.02e-5。|
|P13|初期圧力と各流体ステップの圧力にセル平均を保存する一次投影を使用。単一履歴セル、各辺32分割、dt=0.1 s の排水例で、3ステップの相対質量残差はそれぞれ 6.9234e-8、6.9713e-8、6.9692e-8。Terzaghi 標準初期条件での t50・t90 の BEM 認証は未完了。|
|P14|荷重制御の摩擦のない剛体載荷板を実装した。Mandel の時間刻み 0.03 s の第1ステップでは、各辺2分割の monolithic 解の相対質量残差は 1.77e-4、32分割で 1.34e-8。1ステップの受理はピーク圧・ピーク時刻の認証を含まない。Cryer の球面 BEM との比較も未完了。|

## 再現

リポジトリ直下で以下を実行する。Python の依存関係は `source/elastic_bem_unified/requirements.txt` に従う。

```bash
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=source/elastic_bem_unified
python source/elastic_bem_unified/verify_hydro.py /tmp/hydro.json
python validation/elastoplastic/P10_P14/pressure_projection/march.py
python validation/elastoplastic/P10_P14/pressure_projection/diffusion_history.py
python validation/elastoplastic/P10_P14/pressure_projection/mandel_bem.py --resolution 32 --monolithic
```
