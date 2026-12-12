Attribute VB_Name = "BEM_Navigation"
Option Explicit

'Build-time layout helpers. All links are internal to this workbook.
Public Sub PanelText(ByVal target As Range, ByVal caption As String, ByVal bg As Long, ByVal fg As Long, Optional ByVal strong As Boolean = False, Optional ByVal centered As Boolean = False)
    With target
        .Merge: .Cells(1, 1).Value2 = caption
        .Font.name = "Yu Gothic": .Font.Size = 10: .Font.Bold = strong: .Font.color = fg
        .interior.color = bg: .VerticalAlignment = xlCenter: .WrapText = False
        .HorizontalAlignment = IIf(centered, xlCenter, xlLeft)
        .IndentLevel = IIf(centered, 0, 1)
    End With
End Sub

Private Sub JumpLink(ByVal target As Range, ByVal dest As String, ByVal caption As String)
    Dim cell As Range: Set cell = target.Cells(1, 1)
    If cell.Hyperlinks.count > 0 Then cell.Hyperlinks.Delete
    PanelText target, caption, RGB(226, 239, 245), RGB(18, 80, 113), True, True
    target.parent.Hyperlinks.Add Anchor:=cell, address:="", SubAddress:="'" & dest & "'!A1", TextToDisplay:=caption
    target.Font.name = "Yu Gothic": target.Font.Size = 10: target.Font.Bold = True
    target.Font.color = RGB(18, 80, 113): target.Font.Underline = xlUnderlineStyleNone
End Sub

Public Sub PanelButton(ByVal target As Range, ByVal action As String, ByVal caption As String, ByVal bg As Long)
    Dim b As shape, s As Worksheet: Set s = target.parent
    On Error Resume Next: s.shapes("Go_" & action).Delete: On Error GoTo 0
    Set b = s.shapes.AddShape(msoShapeRoundedRectangle, target.left + 3, target.Top + 2, target.width - 6, target.height - 4)
    With b
        .name = "Go_" & action: .OnAction = action: .AlternativeText = caption
        .Adjustments.item(1) = 0.12: .Fill.ForeColor.RGB = bg: .line.Visible = msoFalse: .Shadow.Visible = msoFalse
        .Placement = xlFreeFloating
        .TextFrame.Characters.text = caption
        .TextFrame.HorizontalAlignment = xlHAlignCenter: .TextFrame.VerticalAlignment = xlVAlignCenter
        .TextFrame.MarginTop = 0: .TextFrame.MarginBottom = 0: .TextFrame.MarginLeft = 1: .TextFrame.MarginRight = 1
        With .TextFrame.Characters.Font
            .name = "Yu Gothic": .Size = 10: .Bold = True: .color = vbWhite
        End With
    End With
End Sub

Private Sub HomeStatus(ByVal target As Range, ByVal formulaText As String)
    PanelText target, "", RGB(236, 246, 242), RGB(20, 79, 69), True, True
    target.Cells(1, 1).Formula = formulaText
    target.ShrinkToFit = True
End Sub

Public Sub SetupNavigation()
    Dim home As Worksheet, op As Worksheet, view As Worksheet, s As Worksheet
    Dim navy As Long, teal As Long, sky As Long, ink As Long, fog As Long, muted As Long
    Dim i As Long, item As Variant, b As shape, actions As Variant, labels As Variant, w As Double
    navy = RGB(25, 55, 80): teal = RGB(0, 107, 108): sky = RGB(39, 91, 124)
    ink = RGB(30, 61, 84): fog = RGB(242, 246, 249): muted = RGB(69, 92, 111)
    Set op = WS("操作")
    On Error Resume Next: Set home = WS("ホーム"): Set view = WS("分布図"): On Error GoTo 0
    If home Is Nothing Then
        Set home = ThisWorkbook.Worksheets.Add(Before:=op): home.name = "ホーム"
    End If
    If view Is Nothing Then
        Set view = ThisWorkbook.Worksheets.Add(After:=WS("精度確認")): view.name = "分布図"
    End If
    For Each s In ThisWorkbook.Worksheets
        If s.Visible = xlSheetVisible Then
            s.Activate: ActiveWindow.DisplayGridlines = False
        End If
        If s.name <> "ホーム" And s.name <> "分布図" And s.name <> "メッシュ表示" And s.name <> "断面比較" Then
            s.rows(1).RowHeight = 20
            If s.name = "精度確認" Then
                JumpLink s.Range("B1"), "ホーム", "← ホーム"
            Else
                JumpLink s.Range("A1:B1"), "ホーム", "← ホームに戻る"
            End If
        End If
        Select Case s.name
        Case "ホーム", "操作": s.Tab.color = navy
        Case "材料", "領域", "輪郭2D", "境界条件", "接合", "評価点": s.Tab.color = RGB(223, 168, 58)
        Case "精度確認", "分布図", "内点結果", "境界結果", "メッシュ表示": s.Tab.color = teal
        Case Else: s.Tab.color = RGB(144, 162, 177)
        End Select
    Next s
    With home
        .Activate: .Range("A1:N26").UnMerge: .Range("A1:N26").Clear
        .columns("A").ColumnWidth = 2: .columns("N").ColumnWidth = 2: .columns("B:M").ColumnWidth = 10.6
        .rows("1:26").RowHeight = 21: .rows(1).RowHeight = 6: .rows(2).RowHeight = 30
        For Each item In Array(4, 7, 10, 14, 18, 22, 25): .rows(item).RowHeight = 6: Next item
        .rows(12).RowHeight = 31: .rows(16).RowHeight = 31: .rows(20).RowHeight = 31
        .Range("A1:N26").interior.color = vbWhite
        PanelText .Range("B2:J2"), "弾性 BEM    /    解析ホーム", navy, vbWhite, True
        .Range("B2:J2").Font.Size = 15
        JumpLink .Range("K2:M2"), "使い方", "使い方・単位  →"
        PanelText .Range("B3:M3"), "最初は保存済みの例で「VBA解析実行」を押してください。条件を変えるときは、黄色の入力欄を編集します。", fog, muted
        HomeStatus .Range("B5:D5"), "=""モデル   ""&'操作'!B5&""  /  ""&'操作'!B13"
        HomeStatus .Range("E5:G5"), "=IF(LEFT('操作'!B17,4)=""生成済み"",""境界要素   ""&'操作'!B19&""   /   ""&'操作'!B21&"" DOF"",""メッシュを生成してください"")"
        HomeStatus .Range("H5:M5"), "='操作'!B22"
        HomeStatus .Range("B6:G6"), "='操作'!B17"
        HomeStatus .Range("H6:M6"), "=IF(COUNTIF('精度確認'!C5:C9,""要確認"")>0,""精度に要確認の項目があります"",IF(COUNTIF('精度確認'!C5:C9,""未確認"")>0,""精度比較に未確認の項目があります"",""確認項目は基準内です""))"
        For Each item In Array("H5:M5", "H6:M6", "B6:G6")
            With .Range(item)
                .FormatConditions.Delete
                With .FormatConditions.Add(Type:=xlExpression, Formula1:="=OR(ISNUMBER(SEARCH(""未""," & .Cells(1, 1).address & ")),ISNUMBER(SEARCH(""要""," & .Cells(1, 1).address & ")),ISNUMBER(SEARCH(""失敗""," & .Cells(1, 1).address & ")))")
                    .interior.color = RGB(255, 241, 211): .Font.color = RGB(115, 71, 22)
                End With
            End With
        Next item
        PanelText .Range("B8:M8"), "01    条件を入力する      /      左から必要なシートを開きます。接合は複数領域を結ぶときに使います。", navy, vbWhite, True
        i = 0
        For Each item In Array("操作", "材料", "領域", "境界条件", "接合", "評価点")
            JumpLink .Cells(9, 2 + i * 2).Resize(1, 2), CStr(item), IIf(i = 0, "解析設定", CStr(item))
            i = i + 1
        Next item
        PanelText .Range("B11:M11"), "02    計算する      /      メッシュを確認してから解析します。計算中は Esc で中断できます。", navy, vbWhite, True
        PanelButton .Range("B12:E12"), "BEM_Check", "入力チェック", sky
        PanelButton .Range("F12:I12"), "BEM_Generate", "メッシュ生成", sky
        PanelButton .Range("J12:M12"), "BEM_Solve", "VBA解析実行", teal
        JumpLink .Range("B13:E13"), "ログ", "処理ログ"
        JumpLink .Range("F13:I13"), "メッシュ表示", "現在のメッシュ"
        JumpLink .Range("J13:M13"), "境界結果", "境界の変位と表面力"
        PanelText .Range("B15:M15"), "03    結果と精度を確かめる      /      分布図と精度比較では追加の計算を行います。", navy, vbWhite, True
        PanelButton .Range("B16:E16"), "BEM_PlotFields", "分布図を更新", teal
        PanelButton .Range("F16:I16"), "BEM_CompareAccuracy", "精度を比較", teal
        PanelButton .Range("J16:M16"), "BEM_Export", "JSON・CSV 出力", sky
        JumpLink .Range("B17:E17"), "分布図", "応力・変形・主応力"
        JumpLink .Range("F17:I17"), "精度確認", "釣合い・次数・メッシュ"
        JumpLink .Range("J17:M17"), "内点結果", "内点の変位と応力"
        .rows(18).RowHeight = 21
        JumpLink .Range("B18:E18"), "断面比較", "断面を指定・基準と比較"
        PanelText .Range("F18:M18"), "始点と終点を指定して、荷重や材料を変更した前後の値を比較できます。", fog, muted
        PanelText .Range("B19:M19"), "04    別の例を試す・結果を取り込む      /      サンプルは現在の入力を置き換えます。先に別名で保存してください。", fog, ink, True
        PanelButton .Range("B20:E20"), "BEM_Sample2D", "2D サンプル読込", muted
        PanelButton .Range("F20:I20"), "BEM_Sample3D", "3D サンプル読込", muted
        PanelButton .Range("J20:M20"), "BEM_Import", "結果 CSV 取込", muted
        PanelText .Range("B21:M21"), "単位   m・kN・kPa      /      2D の合力は奥行き 1 m 当たり。各シートの左上からホームに戻れます。", fog, muted
        .PageSetup.PrintArea = "$B$2:$M$21": .PageSetup.Orientation = xlLandscape
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        ActiveWindow.Zoom = 85: ActiveWindow.ScrollRow = 1: ActiveWindow.ScrollColumn = 1
        .Range("A1").Select
    End With
    With op
        .Activate: ActiveWindow.Zoom = 85
        .rows("2:61").RowHeight = 20: .rows(2).RowHeight = 30
        .Range("A2:D61").Font.name = "Yu Gothic": .Range("A2:D61").Font.Size = 10
        .columns("A").ColumnWidth = 32: .columns("B").ColumnWidth = 36: .columns("D").ColumnWidth = 73
        PanelText .Range("A2:D2"), "解析設定    /    弾性 BEM", navy, vbWhite, True
        .Range("A2:D2").Font.Size = 15
        PanelText .Range("A3:D3"), "黄色は入力、灰色は現在の次元では使わない欄です。通常は基本設定だけで解析できます。", fog, muted
        PanelText .Range("A4:B4"), "01    基本設定", navy, vbWhite, True
        PanelText .Range("D4"), "選択の目安", navy, vbWhite, True
        PanelText .Range("A15:B15"), "02    計算の状態", navy, vbWhite, True
        PanelText .Range("D15"), "実行メニュー", navy, vbWhite, True
        PanelText .Range("A33:D33"), "03    詳細設定    /    積分精度と計算上限", navy, vbWhite, True
        .rows("62:65").RowHeight = 21
        PanelText .Range("A62:D62"), "05    局所細分化と繰り返し解析", navy, vbWhite, True
        .Range("A63").Value2 = "2D 局所細分化の段階"
        .Range("A64").Value2 = "演算子を再利用"
        .Range("A65").Value2 = "2D 接合の分割を自動整合"
        .Range("D65").Value2 = "1 で有効。端点が一致する直線辺を共通の分割に調整"
        .Range("D63").Value2 = "0 は一様分割。1～4 は評価点に近い境界を段階的に細分化"
        .Range("D64").Value2 = "1 で有効。境界条件の数値だけを変えた再解析を短縮"
        .Range("A63:D65").Font.name = "Yu Gothic": .Range("A63:D65").Font.Size = 10
        .Range("A63:A65").interior.color = fog: .Range("A63:A65").Font.color = ink
        .Range("B63:B65").interior.color = RGB(255, 243, 203): .Range("B63:B65").Font.color = RGB(13, 70, 144)
        .Range("D63:D65").Font.color = muted: .Range("D63:D65").ShrinkToFit = True
        .Range("B63:B65").Validation.Delete
        .Range("B63").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, "0,1,2,3,4"
        .Range("B64").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, "0,1"
        .Range("B65").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, "0,1"
        If IsEmpty(.Range("B65").Value2) Then .Range("B65").Value2 = 0
        If IsEmpty(.Range("B63").Value2) Then .Range("B63").Value2 = 0
        If IsEmpty(.Range("B64").Value2) Then .Range("B64").Value2 = 1
        PanelText .Range("A48:D48"), "04    詳細設定    /    FMM・GMRES", navy, vbWhite, True
        .Range("A5:A13,A16:A23,A34:A43,A49:A61").interior.color = fog
        .Range("D5:D13,D34:D43,D49:D61").Font.color = muted
        .Range("A5:A13,A16:A23,A34:A43,A49:A61").Font.color = ink
        .Range("B5:B13,B34:B43,B49:B61").interior.color = RGB(255, 243, 203)
        .Range("B5:B13,B34:B43,B49:B61").Font.color = RGB(13, 70, 144)
        .Range("B16:B23").interior.color = RGB(228, 244, 239): .Range("B16:B23").Font.color = RGB(19, 82, 70)
        .Range("B16:B23,D5:D13,D34:D43,D49:D61").ShrinkToFit = True
        .Range("D16").ClearContents
        actions = Array("BEM_Check", "BEM_Generate", "BEM_Solve", "BEM_Preview", "BEM_Export", "BEM_Import", "BEM_Sample2D", "BEM_Sample3D")
        labels = Array("入力チェック", "メッシュ生成", "VBA解析実行", "メッシュ再表示", "JSON・CSV 出力", "結果 CSV 取込", "2D サンプル読込", "3D サンプル読込")
        For i = .shapes.count To 1 Step -1
            If left$(.shapes(i).OnAction, 4) = "BEM_" Then .shapes(i).Delete
        Next i
        w = .Range("D16").width / 2
        For i = 0 To UBound(actions)
            PanelButton .Cells(16 + (i \ 2) * 2, 4).Resize(2, 1), CStr(actions(i)), CStr(labels(i)), IIf(i = 2, teal, IIf(i > 5, muted, sky))
            Set b = .shapes("Go_" & actions(i))
            b.width = w - 8: b.left = .Range("D16").left + (i Mod 2) * w + 4
        Next i
        PanelText .Range("A25:D25"), "サンプルの読込は入力を置き換えます。編集中のモデルは先に別名で保存してください。", RGB(255, 245, 222), RGB(115, 71, 22)
        For Each item In Array(26, 27, 28, 30, 45, 46)
            .Cells(item, 1).Resize(1, 4).Merge: .Cells(item, 1).ShrinkToFit = True: .Cells(item, 1).Font.color = muted
        Next item
        ActiveWindow.ScrollRow = 1: ActiveWindow.ScrollColumn = 1: .Range("A1").Select
    End With
    PanelText WS("領域").Range("D1:J1"), "POLYGON の頂点は「輪郭2D」で入力・CSV 取込できます。", fog, ink
    With WS("輪郭2D")
        PanelButton .Range("F5:J6"), "BEM_ImportContour", "輪郭 CSV 取込", teal
        PanelText .Range("F7:N7"), "見出し x_m,y_m の下に頂点の X 座標と Y 座標を並べます。", fog, ink
    End With
    SetupFieldView view
    JumpLink view.Range("B1:I1"), "ホーム", "← ホーム"
    home.Activate
End Sub

