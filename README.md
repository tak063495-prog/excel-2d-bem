# Elastic BEM 2D / 3D — Excel VBA

弾性境界要素法（BEM）の解析本体をExcel VBAへ移植したブックです。
入力、オートメッシュ、dense/FMM演算、GMRES、内部変位・応力、結果出力をWindows版Excel内で実行します。
通常の解析にPythonや外部の数値計算DLLは不要です。

EXSSAS多層地盤の指定水圧・内部塑性・安全率推定は、別の任意の[Python追加機能](tools/exssas/README.md)です。Excelからの起動用シートも構築できます。推定値、解析上限、未解決の数値試行を区別し、セル間の強度超過とメッシュ依存を別途確認します。

[輪郭CSVの取込](docs/usage.md#輪郭csvを使う) ・ [接合の自動整合](docs/usage.md#異なる分割の辺を接合する) ・ [2D定常浸透流と有効応力](tools/exssas/README.md#定常浸透流から有効応力を求める)

[ホーム画面](docs/excel-home.png) ・ [境界の編集](docs/excel-mesh.png) ・ [応力と変形](docs/excel-plot.png) ・ [断面比較](docs/excel-section.png) ・ [基礎と地盤の連成例](docs/excel-advanced.png)

[Python拡張版の解析ツール](tools/exssas/README.md#解析ツールを使う)では、線形弾性の基礎と地盤を両方ともBEMで解けます。比較用の梁モデル、荷重組合せ、施工段階、シェル、圧密・浸透、試行すべり面の探索も選べます。

[強度低減の再試行・塑性セルの検証と多層すべり面探索](tools/exssas/README.md#強度低減の刻みと塑性セルの検証)の設定例も参照してください。

## ダウンロードと実行

- [VBA組込済みExcelブック](outputs/bem_vba_stage3/Elastic_BEM_VBA_Full.xlsm)
- [標準版の配布一式 ZIP](outputs/Elastic_BEM_VBA_Stage3.zip)
- [Python 拡張版 ZIP](outputs/Elastic_BEM_Python.zip) ・ [初回の準備と基礎の計算例](tools/exssas/start_excel.md)
- [詳細な操作説明](outputs/bem_vba_stage3/FMM・操作説明.md)
- [使い方・2D/3Dの入力例](docs/usage.md)
- [注意事項・精度確認](docs/limitations.md)
- [BEM・特異積分・FMM・GMRESの原理](docs/bem-principles.md)
- [issue #1の修正内容と検証](docs/issue-1.md)
- [検証結果](outputs/bem_vba_stage3/検証結果.json)

1. ブックをWindows版Excelで開き、マクロを有効にします。
2. 「ホーム」で「解析設定」を開き、「操作」B5で2D/3D、B6で2Dの平面状態、B7で定数0/二次2を選びます。
3. 「材料」「領域」「境界条件」「接合」「評価点」を入力して「メッシュ生成」を押します。[図と一覧から境界条件を編集](docs/usage.md#メッシュ図から境界条件を変更する)できます。
4. B13で`auto` / `dense` / `fmm`を選び、「VBA解析実行」を押します。
5. 「精度確認」で力とモーメントの釣合いを確認し、[次数・メッシュの比較](docs/usage.md#精度を比較する)を実行します。
6. 「分布図を更新」で[応力・変形・面内主応力](docs/usage.md#ホームと分布図)を確認します。
7. 「境界結果」「内点結果」を確認し、「JSON・CSV出力」で保存します。
8. 「断面比較」で[指定した線上の応力・変位を変更前後で比較](docs/usage.md#断面で荷重変更前後を比較する)します。
9. 「精度確認」から[モデルの保存と計算概要PDFの出力](docs/usage.md#計算概要とモデルを保存する)ができます。

FMM・GMRESの設定はB49:B61、[評価点近くの局所細分化と演算子の再利用](docs/usage.md#評価点の近くを細分化する)はB63:B64です。2Dの直線辺で分割数が異なるときは、B65を1にして共通の分割を生成できます。初期モデルは各辺16分割の2D二次要素で、FMMによる解析結果を保存しています。

2026-10-09に[issue #1](https://github.com/tak063495-prog/excel-2d-bem/issues/1)を確認し、大座標の2D面積判定と自己DE積分を修正しました。
領域の局所座標で計算し、結果の位置には元の絶対座標を保存します。数値のテキスト出力もDouble精度を保持する形式へ修正しています。
内部場評価時の実行時エラー13につながる、座標原点の初期化漏れも修正しました。

[地盤の層別定数・初期応力・施工段階と帯基礎の沈下](tools/exssas/README.md#層別材料と施工段階)に入力例を掲載しています。

[基礎と地盤を両方BEMで解く例・梁との比較・三次元の板と地盤の連成](tools/exssas/README.md#基礎構造と地盤の相互作用)を追加しました。

[弾性BEMと排水を連成する圧密・自由水面・非定常浸透流](tools/exssas/README.md#圧密と水位変動)は追加のPython解析から実行できます。

[安全率の細分化試験・円弧と非円弧の比較・材料と水位の感度](tools/exssas/README.md#安全率の細分化試験と独立したすべり面比較)の実行例を掲載しています。

## 実装

- 2D平面ひずみ・平面応力、3D線形等方弾性。
- 定数／不連続二次要素、Gauss／DE積分、自己項と境界近傍の処理。
- 混合境界条件、異材の完全接合、[線形分布・法線圧](docs/usage.md#境界条件の種類と符号)、内部変位・応力6成分、von Mises応力・最大せん断応力。
- [Pythonの構造解析](tools/exssas/README.md#構造解析の荷重組合せ)で直線辺の開口、自重・温度変化と荷重組合せ、断面力を計算できます。
- 四分木／八分木、Chebyshev展開、上向き伝達・M2L・下向き伝達、近傍ブロック疎行列、容量制限付きLRUキャッシュ。
- ブロック前処理付き再始動GMRES。前処理の擬似逆は片側Jacobi SVD。denseではLUも選択できます。
- JSON、メッシュ／結果CSV、VTK、NumPy互換NPZ、演算・積分の詳細レポート。

FMM経路は全G/H行列やモデル全体の密行列を生成しません。`auto`はVBAで測定した演算時間とメモリ見積りにより領域ごとに選択します。

入力表は2D RECT/CIRCLE/POLYGON、3D BOX/SPHEREを扱います。境界グループ内の条件は一定値です。
穴を含む任意CAD形状、領域ごとに異なる次数、節点が一致しないままの接合や接触は入力画面の対応範囲に含みません。
「収束OK」は線形残差と内点積分の判定です。FMM展開誤差・離散化誤差はpとメッシュを変えた比較で確認してください。

## ソースと検証の再実行

`vba_src/`は編集用UTF-8ソース、`outputs/bem_vba_stage3/vba/`はVBEにインポートするWindows形式です。
ThisWorkbookのコードは標準モジュールではなく、ブックモジュールへ貼り付けます。
`source/elastic_bem_unified/elasticbem/`は添付元Pythonの数値比較用です。

2026-12-13、Windows版Excel 16.0で、Pythonとの作用ベクトル・境界解・内部場の比較と、Excelの入出力・設定変更を再検証しました。
2D 1536未知数、3D二次1224未知数を含みます。dense/FMM併用、材料定数の範囲、設定変更後の無効化、評価点なし、複数領域の結果順序、失敗後の再実行も確認しています。
精度比較、分布図、演算子の再利用、輪郭と接合の検査も含めた最新の件数と数値は[検証結果JSON](outputs/bem_vba_stage3/検証結果.json)で確認できます。

以下のPythonは開発・比較検証に使用します。利用者のVBA解析には不要です。
Python 3.12、NumPy、SciPy、pywin32、threadpoolctl、Shapely、Triangleなどと、Windows版デスクトップExcelを使用します。
検証時はExcelの「VBAプロジェクト オブジェクト モデルへのアクセスを信頼する」を有効にする必要があります。
通常のブック利用では、この開発用設定は不要です。

```powershell
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements-dev.txt
.venv\Scripts\python.exe verify_fmm.py
.venv\Scripts\python.exe verify_fmm.py --large-only
.venv\Scripts\python.exe verify_fmm.py --extra-3d
.venv\Scripts\python.exe verify_fmm_features.py
.venv\Scripts\python.exe verify_solver_edges.py --stage3
.venv\Scripts\python.exe verify_regression.py
.venv\Scripts\python.exe verify_accuracy.py
.venv\Scripts\python.exe verify_field_view.py
.venv\Scripts\python.exe verify_refinement.py
.venv\Scripts\python.exe verify_geometry.py
.venv\Scripts\python.exe verify_record.py
.venv\Scripts\python.exe verify_structure.py
.venv\Scripts\python.exe verify_sections.py
.venv\Scripts\python.exe verify_issue1.py
.venv\Scripts\python.exe final_check_fmm.py --native
```

検証スクリプトは専用の非表示Excelを起動し、ブックを読取専用で開きます。検証用VBAを一時注入し、保存せず閉じます。
利用中のExcelブックを閉じる処理はありません。検証用データは`qa_stage3/`、配布用の結果JSONは`outputs/bem_vba_stage3/`に生成されます。最終確認は配布例とZIPを作り直します。
配布ブック内に検証用モジュールやPython起動処理はありません。

GitHub ActionsはExcelを起動せず、ワークブックのホーム画面とボタンの割当、配布ZIPと編集用ソースの一致、初期例のNPZと検証結果の整合性も確認します。マクロと計算結果の実行確認には上記のWindows版Excelによる検証を使います。

ソースを編集した開発者は`update_workbook.py`で既存ブックへ組み込めます。初回に`qa_stage3/pre_issue1.xlsm`へバックアップし、現在の通常版ブックを基にEXSSASを除くVBAを組み込み、コンパイル・初期モデルの解析後に配布xlsmを更新します。現在の独自入力を保持したい場合は、先にブックを別名で保存してください。
`node verify_solver_visuals.mjs --fmm`はartifact-toolによる読取専用の表示・セル検査、`final_check_fmm.py`は組込ソース・配布形式・初期例の確認とZIP生成です。Excel本体でセルエラーと標準グラフを検査する場合は `python final_check_fmm.py --native` を使えます。表示検査にはこの開発環境の`@oai/artifact-tool`が必要で、通常のVBA利用や数値検証には不要です。
