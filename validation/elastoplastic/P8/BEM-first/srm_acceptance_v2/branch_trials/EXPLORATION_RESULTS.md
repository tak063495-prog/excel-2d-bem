# 停止点の対照・一様細分・相補条件試行

元の材料、c/F・atan(tanφ/F)、ψ=0・H=0、非線形根1e-12、境界/構成則/局所1e-8、合力1e-7を維持した。以下のFは釣合い解の負荷パラメータであり、FsまたはFs区間ではない。

Case3の144支持をvirginから576支持へ一様に細分し、支持に整合した境界で同じ5段階の基準経路を再生した。全段階をstrict受理した。同じ独立50点をvirginから再生し、最大指標は28.207993%→4.205171%。支持と境界の両方が変わるため、これだけを一因子の空間収束証拠とはしない。変位制御の追加枝はF=0.72336732393を1点受理後に未解決となった。最後のFから崩壊・Fsを推定しない。

元の144支持の連続釣合い履歴はF=0.94520996563で通常の変位制御が停止した。同一の親状態から固定Fの増分0.0001/0.001/0.005も通常の線探索で未解決、既存のactive globalizationでも反復上限となった。Jacobian-free LGMRES試行も最大残差8.83479e-7で棄却した。親履歴と棄却結果は保存した。

同じ親・同じ固定目標F=0.94620996563に対し、6面の塑性乗数を独立未知数としてFischer–Burmeister相補条件を連立する試作を追加した。境界未知数は既存の消去を使い、固有応力576と乗数864の計1440未知数を解く。これは縮約による高速化の主張ではない。最終候補は相補条件だけでなく、元のexact-return残差・fresh独立物理認証・局所commitをすべて満たす場合だけ受理する。

この試行は相補残差1.62410e-17、元の構成則残差6.93889e-18、合力1.74356e-8で釣合い解を得た。同一目標の通常解法が未解決だったことと合わせ、少なくともこの停止点を物理解の不存在や崩壊として扱えないことを確認した。Case1〜4の停止原因全体を一意に確定した結果ではない。追加の連続枝は別保存する。

解析ヤコビアンは塑性流れと試行応力の主軸回転を含む。摩擦角0°のF=2、摩擦角30°のF=4の独立な拘束柱の理論応力・塑性ひずみを照合した。後者はψ=0の非関連流れと重複した側方主応力を含む。4支持・斜向き自重の非ゼロ主軸回転結合について方向差分とも比較した。履歴非変更・stale parent拒否・反復予算の不正値拒否を検査した。面内試行主応力そのものが重根のときは未実装の方向微分を捏造せず拒否する。

L1の局所音響指標に対する非関連流れの同状態因果対照、L2〜L4の結果は維持する。新しい釣合い解の存在は空間精度・大域安定性・機構・極限・Fsを認証しない。全CaseのFsはnull、Draft維持、main未変更。

```powershell
python validation/elastoplastic/P8/BEM-first/verify_complementarity_strength.py
python validation/elastoplastic/P8/BEM-first/verify_krylov_strength.py
python validation/elastoplastic/P8/BEM-first/verify_srm_exploration.py
python validation/elastoplastic/P8/BEM-first/verify_prototype_capabilities.py
python validation/elastoplastic/P8/BEM-first/verify_localization_trials.py
```

入力、受理履歴、失敗時の残差、原コードのハッシュと実行ソースの一致を保存した。途中で反復予算の型検証を追加したため、最初の相補条件試行の実行ソースは`complementarity_retry/execution_driver.py`としてハッシュ一致を確認している。既存出力を上書きして試行を繰り返さない。
