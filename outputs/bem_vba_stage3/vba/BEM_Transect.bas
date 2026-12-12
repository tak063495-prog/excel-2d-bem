Attribute VB_Name = "BEM_Transect"
Option Explicit

Private currentKey As String, currentModel As String, currentCount As Long

Public Sub SetupSection()
    Dim s As Worksheet, navy As Long, ink As Long, pale As Long, teal As Long, i As Long
    On Error Resume Next: Set s = WS("断面比較"): On Error GoTo 0
    If s Is Nothing Then
        Set s = ThisWorkbook.Worksheets.Add(After:=WS("分布図")): s.name = "断面比較"
    End If
    navy = RGB(25, 55, 80): teal = RGB(0, 107, 108): pale = RGB(236, 243, 247): ink = RGB(30, 61, 84)
    With s
        .Activate: ActiveWindow.DisplayGridlines = False: ActiveWindow.Zoom = 80
        .Tab.color = teal
        If .ChartObjects.count > 0 Then .ChartObjects.Delete
        .Range("A1:O226").UnMerge: .Range("A1:O226").Clear
        .columns("A:K").ColumnWidth = 13.7: .columns("M:O").Hidden = True
        .rows("1:25").RowHeight = 20: .rows(2).RowHeight = 28: .rows(8).RowHeight = 30
        .Range("A1:K226").Font.name = "Yu Gothic": .Range("A1:K226").Font.Size = 10
        .Range("A1:K226").interior.color = vbWhite: .Range("A1:K226").VerticalAlignment = xlCenter
        PanelText .Range("A1:B1"), "← ホームに戻る", pale, ink, True
        .Hyperlinks.Add .Range("A1"), "", "'ホーム'!A1", , "← ホームに戻る"
        PanelText .Range("C1:E1"), "メッシュと境界条件", pale, ink, True
        .Hyperlinks.Add .Range("C1"), "", "'メッシュ表示'!A1", , "メッシュと境界条件"
        PanelText .Range("F1:H1"), "応力と変形の分布図", pale, ink, True
        .Hyperlinks.Add .Range("F1"), "", "'分布図'!A1", , "応力と変形の分布図"
        PanelText .Range("I1:K1"), "計算精度と保存", pale, ink, True
        .Hyperlinks.Add .Range("I1"), "", "'精度確認'!A1", , "計算精度と保存"
        PanelText .Range("A2:K2"), "断面比較    /    指定した直線上の変位・応力", navy, vbWhite, True
        .Range("A2").Font.Size = 14
        .Range("B3:D3").Value2 = Array("領域 ID", "表示量", "点数")
        PanelText .Range("E3:G3"), "現在のケース名", pale, ink, True, True
        PanelText .Range("H3:K3"), "比較用に保存したケース", pale, ink, True, True
        .Range("A4:D4").Value2 = Array("条件", "自動", "σxx", 21)
        With .Range("C4").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "ux,uy,uz,σxx,σyy,σzz,τxy,τyz,τzx,von Mises,最大せん断"
        End With
        .Range("E4:G4").Merge: .Range("E4:G4,H4:K4").ShrinkToFit = True: .Range("E4").NumberFormat = "@": .Range("E4").Value2 = "ケース 1"
        PanelText .Range("H4:K4"), "未保存", pale, ink, True, True
        .Range("B5:G5").Value2 = Array("始点 X", "始点 Y", "始点 Z", "終点 X", "終点 Y", "終点 Z")
        .Range("A6:G6").Value2 = Array("座標 [m]", 0.1, 0.5, 0, 0.9, 0.5, 0)
        PanelText .Range("H5:K5"), "2D は Z = 0。点数は 2 ～ 201。", pale, ink
        PanelText .Range("H6:K6"), "「自動」は先頭の領域を使います。", pale, ink
        .Range("A3:G6").HorizontalAlignment = xlCenter
        .Range("A3:D3,A4,A5:G5,A6").interior.color = pale
        .Range("A3:D3,A4,A5:G5,A6").Font.Bold = True
        .Range("B4:G4,B6:G6").interior.color = RGB(255, 245, 208)
        .Range("B4:G4,B6:G6").Font.color = RGB(23, 78, 130)
        PanelText .Range("A7:K7"), "① 断面を計算    ② 比較の基準に保存    ③ 荷重・材料とケース名を変更    ④ もう一度計算して差を確認", pale, ink
        PanelButton .Range("A8:C8"), "BEM_Section", "断面を計算", teal
        PanelButton .Range("D8:F8"), "BEM_KeepSection", "比較の基準に保存", RGB(39, 91, 124)
        PanelButton .Range("G8:I8"), "BEM_SectionPDF", "断面図を PDF に保存", RGB(39, 91, 124)
        PanelButton .Range("J8:K8"), "BEM_SaveSnapshot", "Excel に保存", RGB(69, 92, 111)
        PanelText .Range("A9:K9"), "", pale, ink, True
        PanelText .Range("A24:K24"), "距離は始点からの長さ。領域外・境界上・積分未達は空欄です。差は現在値から基準値を引いたものです。", pale, ink
        .Range("A25:K25").Value2 = Array("番号", "距離 [m]", "X [m]", "Y [m]", "Z [m]", "現在値", "基準値", "差", "現在の判定", "基準の判定", "単位")
        .Range("A25:K25").interior.color = navy: .Range("A25:K25").Font.color = vbWhite
        .Range("A25:K25").HorizontalAlignment = xlCenter
        .Range("B26:E226").NumberFormat = "0.00000"
        .Range("F26:H226").NumberFormat = "0.0000E+00"
        .Range("I26:K226").HorizontalAlignment = xlCenter
        For i = 26 To 226 Step 2
            .Range("A" & i & ":K" & i).interior.color = pale
        Next i
        .PageSetup.PrintArea = "$A$2:$K$24": .PageSetup.Orientation = xlLandscape
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        .Range("A1").Select
    End With
    InvalidateSection
End Sub

Public Sub InvalidateSection()
    Dim s As Worksheet, savedEvents As Boolean
    currentKey = "": currentModel = "": currentCount = 0
    savedEvents = Application.EnableEvents
    On Error GoTo Done
    Set s = WS("断面比較")
    Application.EnableEvents = False
    If s.ChartObjects.count > 0 Then s.ChartObjects.Delete
    If s.Range("A26").Value2 <> "" Then s.Range("A26:K226").ClearContents
    s.Range("A9").Value2 = "断面の始点・終点を入力し、「断面を計算」を押してください。"
Done:
    Application.EnableEvents = savedEvents
End Sub

Private Function SectionSettings(ByVal s As Worksheet, ByVal id As String) As String
    Dim j As Long, text As String
    text = CurrentDimension() & "|" & id & "|" & TextAt(s, 4, 3) & "|" & NumberAt(s, 4, 4)
    For j = 2 To 7
        text = text & "|" & CStr(NumberAt(s, 6, j))
    Next j
    SectionSettings = text
End Function

Private Function ReadSectionValue(ByVal item As Long, ByVal entry As Variant) As Double
    Dim measures As Variant
    If item <= 9 Then
        ReadSectionValue = entry(4 + item)
    Else
        measures = StressMeasures(entry(8), entry(9), entry(10), entry(11), entry(12), entry(13))
        ReadSectionValue = measures(item - 10)
    End If
End Function

Private Sub PlotSection(ByVal s As Worksheet, ByVal n As Long, ByVal compare As Boolean, ByVal title As String)
    Dim graph As ChartObject, curve As series, j As Long
    With s.Range("A10:K23")
        Set graph = s.ChartObjects.Add(.left, .Top, .width, .height)
    End With
    graph.name = "BEMSection"
    With graph.chart
        .ChartType = xlXYScatterLines: .DisplayBlanksAs = xlNotPlotted
        Do While .SeriesCollection.count > 0
            .SeriesCollection(1).Delete
        Loop
        For j = 0 To IIf(compare, 1, 0)
            Set curve = .SeriesCollection.NewSeries
            curve.name = IIf(j = 0, "現在  ", "基準  ") & TextAt(s, 4, 5 + 3 * j)
            curve.XValues = s.Range("B26").Resize(n, 1)
            curve.values = s.Cells(26, 6 + j).Resize(n, 1)
            curve.Format.line.ForeColor.RGB = IIf(j = 0, RGB(0, 107, 108), RGB(207, 108, 36))
            curve.Format.line.weight = 1.8
            If j = 1 Then curve.Format.line.DashStyle = msoLineDash
            curve.MarkerStyle = IIf(j = 0, xlMarkerStyleCircle, xlMarkerStyleSquare)
            curve.MarkerSize = 4
        Next j
        .HasLegend = True: .Legend.position = xlLegendPositionBottom
        .HasTitle = True: .ChartTitle.text = title
        .axes(xlCategory).HasTitle = True: .axes(xlCategory).AxisTitle.text = "始点からの距離 [m]"
        .axes(xlCategory).TickLabels.NumberFormat = "0.###"
        .axes(xlValue).TickLabels.NumberFormat = "General"
        .axes(xlCategory).MinimumScale = 0: .axes(xlCategory).MaximumScale = s.Cells(25 + n, 2).Value2
        .axes(xlCategory).TickLabelPosition = xlTickLabelPositionLow
        .ChartArea.Font.name = "Yu Gothic": .ChartArea.Font.Size = 10: .ChartArea.Format.line.Visible = msoFalse
    End With
End Sub

Public Function API_Section() As String
    Dim s As Worksheet, sr As CSolveRegion, item As Variant, status As String, id As String, k As Variant
    Dim name As String, title As String, units As String, signature As String, before As String, control As String
    Dim a As Variant, b As Variant, p As Variant, data() As Variant, entry As Variant, base As Variant
    Dim length As Double, n As Long, i As Long, j As Long, count As Double, valid As Long, matched As Long
    Dim oldEvents As Boolean, oldScreen As Boolean, oldStatus As Variant, oldCancel As Long, compare As Boolean
    If Busy Then API_Section = "ERROR: 処理中です。": Exit Function
    oldEvents = Application.EnableEvents: oldScreen = Application.ScreenUpdating
    oldStatus = Application.StatusBar: oldCancel = Application.EnableCancelKey
    On Error GoTo Failed
    Set s = WS("断面比較"): InvalidateSection
    count = NumberAt(s, 4, 4)
    If count < 2 Or count > 201 Or Int(count) <> count Then Fail "点数は 2 ～ 201 の整数で指定してください。"
    n = CLng(count)
    name = TextAt(s, 4, 5)
    If Len(name) < 1 Or Len(name) > 32 Then Fail "ケース名は 1 ～ 32 文字で入力してください。"
    item = 0
    For Each k In Array("ux", "uy", "uz", "σxx", "σyy", "σzz", "τxy", "τyz", "τzx", "von Mises", "最大せん断")
        item = item + 1
        If CStr(k) = TextAt(s, 4, 3) Then status = "matched": Exit For
    Next k
    If status <> "matched" Then Fail "表示量をリストから選んでください。"
    units = IIf(item <= 3, "m", "kPa")
    a = Array(NumberAt(s, 6, 2), NumberAt(s, 6, 3), NumberAt(s, 6, 4))
    b = Array(NumberAt(s, 6, 5), NumberAt(s, 6, 6), NumberAt(s, 6, 7))
    If CurrentDimension() = 2 Then
        If a(2) <> 0 Or b(2) <> 0 Then Fail "2D は始点と終点の Z を 0 にしてください。"
        If item = 3 Or item = 8 Or item = 9 Then Fail "2D で有効な表示量を選んでください。"
    End If
    length = Sqr((b(0) - a(0)) ^ 2 + (b(1) - a(1)) ^ 2 + (b(2) - a(2)) ^ 2)
    If length = 0 Then Fail "始点と終点を異なる位置に指定してください。"
    control = TextAt(s, 4, 2): id = control: before = SectionSettings(s, control)
    If SolveData Is Nothing Or LastSolvedFingerprint <> InputFingerprint() Then status = SolveCore()
    If Not SolveConverged Then Fail "線形残差の基準を満たしていないため表示できません。"
    If id = "自動" Or id = "" Then
        For Each k In SolveData.keys: id = CStr(k): Exit For: Next k
    End If
    If Not SolveData.Exists(id) Then Fail "領域 ID が見つかりません。"
    Set sr = SolveData(id)
    signature = SectionSettings(s, id)
    Busy = True: Application.EnableEvents = False: Application.ScreenUpdating = False: Application.EnableCancelKey = xlErrorHandler
    compare = (signature = TextAt(s, 1, 13))
    If compare Then base = s.Range("M26").Resize(n, 2).Value2
    ReDim data(1 To n, 1 To 11)
    For i = 1 To n
        Application.StatusBar = "断面の内点積分  " & i & " / " & n: DoEvents
        p = Array(0#, 0#, 0#)
        data(i, 1) = i: data(i, 2) = length * (i - 1) / (n - 1)
        For j = 0 To 2
            p(j) = a(j) + (b(j) - a(j)) * ((i - 1) / (n - 1))
            data(i, 3 + j) = p(j)
        Next j
        data(i, 11) = units
        If Not StrictlyInside(sr.Ref, p) Then
            data(i, 9) = "領域外"
        ElseIf Not EvaluatePoint(sr, 0, entry, p) Then
            data(i, 9) = "積分未達"
        Else
            data(i, 9) = "OK": valid = valid + 1
            data(i, 6) = ReadSectionValue(CLng(item), entry)
        End If
        If compare Then
            data(i, 10) = base(i, 2)
            If base(i, 2) = "OK" Then
                data(i, 7) = base(i, 1)
                If data(i, 9) = "OK" Then
                    data(i, 8) = data(i, 6) - data(i, 7): matched = matched + 1
                End If
            End If
        End If
    Next i
    If valid = 0 Then Fail "有効な内点がありません。座標と積分設定を見直してください。"
    If InputFingerprint() <> LastSolvedFingerprint Then MarkChanged: Fail "解析条件が変わりました。再計算してください。"
    If before <> SectionSettings(s, TextAt(s, 4, 2)) Or name <> TextAt(s, 4, 5) Then Fail "断面の設定が変わりました。再計算してください。"
    s.Range("A26").Resize(n, 11).Value2 = data
    title = id & "    /    " & TextAt(s, 4, 3) & " [" & units & "]"
    PlotSection s, n, compare, title
    status = title & "    /    有効 " & valid & " / " & n & " 点"
    If compare Then
        status = status & "    /    基準との差を計算できた点 " & matched
    ElseIf TextAt(s, 1, 13) <> "" Then
        status = status & "    /    基準と領域・表示量・位置・点数が異なるため比較を省略"
    End If
    s.Range("A9").Value2 = status
    currentKey = signature: currentModel = LastSolvedFingerprint: currentCount = n
    API_Section = "OK: " & status
    GoTo Finished
Failed:
    API_Section = "ERROR: " & Err.description
    On Error Resume Next
    InvalidateSection
    s.Range("A9").Value2 = API_Section
Finished:
    Application.EnableCancelKey = oldCancel: Application.StatusBar = oldStatus
    Application.EnableEvents = oldEvents: Application.ScreenUpdating = oldScreen: Busy = False
End Function

Private Sub RequireSection()
    If Busy Or currentCount < 2 Or currentKey = "" Then Fail "断面を再計算してください。"
    If currentModel <> InputFingerprint() Then Fail "入力が変わりました。断面を再計算してください。"
End Sub

Public Function API_KeepSection() As String
    Dim s As Worksheet, oldEvents As Boolean
    oldEvents = Application.EnableEvents
    On Error GoTo Failed
    RequireSection
    Application.EnableEvents = False
    Set s = WS("断面比較")
    s.Range("M1").ClearContents
    s.Range("M26:N226").ClearContents
    s.Range("M26").Resize(currentCount, 1).Value2 = s.Range("F26").Resize(currentCount, 1).Value2
    s.Range("N26").Resize(currentCount, 1).Value2 = s.Range("I26").Resize(currentCount, 1).Value2
    s.Range("H4").NumberFormat = "@": s.Range("H4").Value2 = TextAt(s, 4, 5)
    s.Range("M1").Value2 = currentKey
    InvalidateSection
    s.Range("A9").Value2 = "比較の基準に保存しました。ケース名と解析条件を変更して、断面を再計算してください。"
    API_KeepSection = "OK: " & TextAt(s, 4, 8)
    GoTo Finished
Failed:
    API_KeepSection = "ERROR: " & Err.description
Finished:
    Application.EnableEvents = oldEvents
End Function

Public Function API_SectionPDF(ByVal path As String) As String
    Dim fs As Object
    On Error GoTo Failed
    RequireSection
    Set fs = CreateObject("Scripting.FileSystemObject")
    If LCase$(fs.GetExtensionName(path)) <> "pdf" Or fs.FileExists(path) Then Fail "未使用の PDF ファイル名を指定してください。"
    WS("断面比較").ExportAsFixedFormat xlTypePDF, path, xlQualityStandard, False, False
    API_SectionPDF = "OK: " & path
    Exit Function
Failed:
    API_SectionPDF = "ERROR: " & Err.description
End Function

Public Sub BEM_Section()
    Dim msg As String: msg = API_Section()
    If left$(msg, 6) = "ERROR:" Then MsgBox msg, vbExclamation, "断面比較"
End Sub

Public Sub BEM_KeepSection()
    Dim msg As String
    If TextAt(WS("断面比較"), 1, 13) <> "" Then
        If MsgBox("保存済みの基準を今回の結果で置き換えますか？", vbQuestion + vbYesNo + vbDefaultButton2) <> vbYes Then Exit Sub
    End If
    msg = API_KeepSection()
    If left$(msg, 6) = "ERROR:" Then MsgBox msg, vbExclamation, "断面比較"
End Sub

Public Sub BEM_SectionPDF()
    Dim path As Variant, msg As String
    path = Application.GetSaveAsFilename("BEM_section_" & Format$(Now, "yyyymmdd_hhnnss") & ".pdf", "PDF (*.pdf),*.pdf")
    If VarType(path) = vbBoolean Then Exit Sub
    msg = API_SectionPDF(CStr(path))
    If left$(msg, 6) = "ERROR:" Then MsgBox msg, vbExclamation, "断面比較"
End Sub

