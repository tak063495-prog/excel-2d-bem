# 片側加圧の乾燥開口判定（#27）

Windows / Python 3.13で、`test_opening_pressure_sides.py`の10件がPASS。

- 対応点のA/B順を反転し、アフィン圧力・区分体積力の両経路で14.5 kPaの片側圧力を検出。
- 同じ1e-9 kPaの許容差を両側に適用し、許容差上と直上を検査。
- 合成Excel入力から本番CLIを実行。3 m×2 m、c=100 kPa、φ=30°、E=10000 kPa、ν=0.3、切断面x=1 m。水位端が左側・右側にあるケースを、`--body-patches`のON/OFFで各2件実行し、計4件すべてを計算結果の受理前に拒否。
- 水位を地盤より下げた乾燥対照はON/OFFともFs=1の固定切断面試行を受理。全体最小安全率を推定した結果ではない。
- 全CLIケースで入力ブックのバイト列不変を確認。

既存の地盤読込み、切断面の幾何、層状接触、接触則の36件もPASS。圧力が異なる閉接触について、新しい摩擦代表圧力や加圧開口モデルを導入する変更はない。

```powershell
$env:PYTHONPATH='source/elastic_bem_unified'
$env:OPENBLAS_NUM_THREADS='1'
python -B -m pytest validation/slip_surface_dd/2026-12-11/test_opening_pressure_sides.py -q
python -B -m pytest validation/slip_surface_dd/2026-12-11/test_exssas_ground.py validation/slip_surface_dd/2026-12-11/test_exssas_contact_geometry.py validation/slip_surface_dd/2026-12-11/test_layered_contact.py validation/slip_surface_dd/2026-12-05/test_contact.py -q
```

第三者のブック、地形、計算結果は含まない。
