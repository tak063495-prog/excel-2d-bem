Attribute VB_Name = "BEM_Advanced"
Option Explicit

Private Const OPTIONS As String = "基礎と地盤の BEM 連成,荷重組合せ,多層地盤の施工段階,シェルと地盤,圧密と排水,非定常浸透,自由水面,すべり面の探索"
Private Const KEYS As String = "footing,structure,ground,plate,biot,transient,unconfined,stability"

Private Function SelectedAnalysis() As String
    Dim labels As Variant, names As Variant, i As Long
    labels = Split(OPTIONS, ","): names = Split(KEYS, ",")
    For i = 0 To UBound(labels)
        If TextAt(WS("解析ツール"), 4, 5) = labels(i) Then SelectedAnalysis = names(i): Exit Function
    Next i
    Fail "解析の種類を一覧から選んでください。"
End Function

Public Sub SetupAdvanced()
    Dim s As Worksheet, navy As Long, ink As Long, teal As Long, pale As Long, i As Long, labels As Variant
    navy = RGB(25, 55, 80): ink = RGB(30, 61, 84): teal = RGB(0, 107, 108): pale = RGB(236, 243, 247)
    Set s = ThisWorkbook.Worksheets.Add(Before:=ThisWorkbook.Worksheets(1)): s.Name = "解析ツール"
    With s
        .Activate: ActiveWindow.DisplayGridlines = False: ActiveWindow.Zoom = 80
        .Tab.Color = teal
        .Columns("A").ColumnWidth = 2: .Columns("B:P").ColumnWidth = 10: .Columns("H").ColumnWidth = 2
        .Columns("Q:AD").Hidden = True
        .Rows("1:33").RowHeight = 20: .Rows(2).RowHeight = 30: .Rows(9).RowHeight = 31
        .Rows("5:7").RowHeight = 25: .Rows(11).RowHeight = 30: .Rows(30).RowHeight = 30
        .Range("A1:P33").Font.Name = "Yu Gothic": .Range("A1:P33").Font.Size = 10
        .Range("A1:P33").Interior.Color = vbWhite
        .Range("A1:P33").VerticalAlignment = xlCenter
        PanelText .Range("B1:G1"), "標準の弾性 BEM を開く", pale, ink, True
        .Hyperlinks.Add .Range("B1"), "", "'ホーム'!A1", , "標準の弾性 BEM を開く"
        PanelText .Range("I1:P1"), "EXSSAS 地盤の弾塑性 BEM を開く", pale, ink, True
        .Hyperlinks.Add .Range("I1"), "", "'EXSSAS安全率'!A1", , "EXSSAS 地盤の弾塑性 BEM を開く"
        PanelText .Range("B2:P2"), "構造・地盤の解析ツール    /    Python 拡張版", navy, vbWhite, True
        .Range("B2").Font.Size = 14
        PanelText .Range("B3:P3"), "01    解析の種類と Python を選択    /    JSON 欄が空の場合は、同梱の例を使います。標準シートの入力は自動転記されません。", teal, vbWhite, True
        labels = Array("解析の種類", "Python 実行ファイル", "解析条件 JSON", "モデル JSON")
        For i = 4 To 7
            PanelText .Range("B" & i & ":D" & i), CStr(labels(i - 4)), pale, ink, True
            PanelText .Range("E" & i & ":M" & i), "", RGB(255, 245, 208), RGB(23, 78, 130), True
            .Range("E" & i).NumberFormat = "@": .Range("E" & i).ShrinkToFit = True
        Next i
        .Range("E4").Value2 = Split(OPTIONS, ",")(0)
        .Range("E4").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, OPTIONS
        PanelButton .Range("N4:P4"), "BA_Example", "例に戻す", RGB(69, 92, 111)
        PanelButton .Range("N5:P5"), "BA_Python", "Python を選択", RGB(39, 91, 124)
        PanelButton .Range("N6:P6"), "BA_Input", "解析条件を選択", RGB(39, 91, 124)
        PanelButton .Range("N7:P7"), "BA_Model", "モデルを選択", RGB(39, 91, 124)
        PanelText .Range("B8:P8"), "", pale, ink
        PanelButton .Range("B9:D9"), "BA_Run", "解析を実行", teal
        PanelButton .Range("E9:G9"), "BA_Refresh", "結果を更新", RGB(39, 91, 124)
        PanelButton .Range("I9:L9"), "BA_PDF", "結果を PDF に保存", RGB(39, 91, 124)
        PanelButton .Range("M9:P9"), "BEM_SaveSnapshot", "Excel に保存", RGB(69, 92, 111)
        PanelText .Range("B11:P11"), "", pale, ink, True
        .Range("B11").WrapText = True
        PanelText .Range("B12:G12"), "02    解析結果", navy, vbWhite, True
        PanelText .Range("I12:P12"), "03    グラフ    /    詳細値は結果フォルダ内の result.json", navy, vbWhite, True
        PanelText .Range("B13:D13"), "項目", pale, ink, True, True
        PanelText .Range("E13:F13"), "値", pale, ink, True, True
        .Range("G13").Value2 = "単位": .Range("G13").Interior.Color = pale: .Range("G13").Font.Bold = True
        For i = 14 To 27
            PanelText .Range("B" & i & ":D" & i), "", IIf(i Mod 2 = 0, vbWhite, pale), ink
            .Range("E" & i & ":F" & i).Merge: .Range("E" & i & ":G" & i).Interior.Color = .Range("B" & i).Interior.Color
        Next i
        .Range("B14:G27").ShrinkToFit = True: .Range("G13:G27").HorizontalAlignment = xlCenter
        .Range("B14:D27,G14:G27").NumberFormat = "@"
        .Range("I13:P27").Interior.Color = RGB(246, 249, 251)
        PanelText .Range("B29:D29"), "結果フォルダ", pale, ink, True
        PanelText .Range("E29:P29"), "", pale, ink
        .Range("E29").ShrinkToFit = True
        PanelText .Range("B30:P30"), "実行後に「結果を更新」で読み込みます。グラフは最大201点を表示します。入力や分割条件の妥当性は、別途ご確認ください。", pale, ink
        .Range("B30").WrapText = True
        .PageSetup.PrintArea = "$B$2:$P$30": .PageSetup.Orientation = xlLandscape
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        .Range("E4").Select
    End With
    With WS("ホーム")
        .Rows(22).RowHeight = 22: .Range("B22:M22").Merge
        .Hyperlinks.Add .Range("B22"), "", "'解析ツール'!A1", , "Python 拡張版を開く    /    解析ツール・EXSSAS 安全率"
    End With
    With WS("EXSSAS安全率")
        .Hyperlinks.Add .Range("B1"), "", "'解析ツール'!A1", , "← 解析ツールに戻る"
    End With
    AdvancedChanged
End Sub

Private Function ModelRequired(ByVal kind As String) As Boolean
    ModelRequired = kind = "structure" Or kind = "transient" Or kind = "stability"
End Function

Public Sub AdvancedChanged()
    Dim s As Worksheet, kind As String, hint As String
    Set s = WS("解析ツール")
    If s.ChartObjects.Count > 0 Then s.ChartObjects.Delete
    s.Range("B14:G27").ClearContents
    s.Range("B11").Value2 = "未解析    /    実行後、「結果を更新」を押してください。"
    s.Range("E29").Value2 = ""
    On Error Resume Next: kind = SelectedAnalysis(): On Error GoTo 0
    Select Case kind
    Case "stability": hint = "探索条件と斜面形状を指定。Bishop・Janbu の試行面を調べます。弾塑性 BEM は上の EXSSAS 画面から実行します。"
    Case "structure": hint = "解析条件は荷重組合せ、モデルは弾性 BEM から出力した model.json を選びます。"
    Case "transient": hint = "解析条件は時刻ごとの水頭などを含む浸透条件、モデルは弾性 BEM の model.json を指定します。"
    Case "footing": hint = "例では基礎と地盤をともに BEM で解析し、梁と地盤の連成解を併記します。モデル欄は空にしてください。"
    Case Else: hint = "形状・物性を含む解析条件を 1 ファイルで指定します。モデル欄は空にしてください。"
    End Select
    s.Range("B8").Value2 = hint
    s.Range("E7:M7").Interior.Color = IIf(ModelRequired(kind), RGB(255, 245, 208), RGB(231, 236, 240))
End Sub

Private Sub SelectInput(ByVal row As Long)
    Dim path As Variant
    If row = 5 Then
        path = Application.GetOpenFilename("Python (python.exe),python.exe")
    Else
        path = Application.GetOpenFilename("JSON (*.json),*.json")
    End If
    If VarType(path) <> vbBoolean Then WS("解析ツール").Cells(row, 5).Value2 = CStr(path)
End Sub

Public Sub BA_Example()
    WS("解析ツール").Range("E6:M7").ClearContents
End Sub
Public Sub BA_Python()
    SelectInput 5
End Sub
Public Sub BA_Input()
    SelectInput 6
End Sub
Public Sub BA_Model()
    SelectInput 7
End Sub

Private Function AdvancedFiles(ByVal s As Worksheet, ByVal kind As String) As Variant
    Dim source As String, model As String, dir As String, key As String
    dir = ThisWorkbook.Path & "\tools\exssas\"
    source = TextAt(s, 6, 5): model = TextAt(s, 7, 5)
    If source = "" Then
        key = kind
        If kind = "structure" Then key = "loads"
        If kind = "stability" Then key = "search"
        source = dir & key & "_example.json"
    End If
    If ModelRequired(kind) Then
        If model = "" Then
            model = ThisWorkbook.Path & "\outputs\bem_vba_stage3\example\model.json"
            If kind = "stability" Then model = dir & "slope_example.json"
        End If
    ElseIf model <> "" Then
        Fail "この解析ではモデル欄を空にしてください。"
    End If
    AdvancedFiles = Array(source, model)
End Function

Private Function InputDigest(ByVal file As String) As String
    Dim fs As Object
    Set fs = CreateObject("Scripting.FileSystemObject")
    If Len(file) = 0 Then Exit Function
    If Mid$(file, 2, 2) <> ":\" And Left$(file, 2) <> "\\" Then Fail "JSON は絶対パスで指定してください。"
    If LCase$(fs.GetExtensionName(file)) <> "json" Or Not fs.FileExists(file) Then Fail "JSON が見つかりません。入力欄と展開先を確認してください。"
    InputDigest = EXSourceHash(file)
    If Len(InputDigest) <> 64 Then Fail "入力ファイルを読み取れません。"
End Function

Private Function AdvancedKey(ByVal s As Worksheet) As String
    AdvancedKey = TextAt(s, 4, 5) & vbLf & TextAt(s, 5, 5) & vbLf & TextAt(s, 6, 5) & vbLf & TextAt(s, 7, 5)
End Function

Private Function Working(ByVal s As Worksheet) As Boolean
    Dim item As Object, pid As Long, task As String
    If TextAt(s, 3, 27) <> "RUNNING" Then Exit Function
    pid = CLng(s.Range("AA4").Value2): task = TextAt(s, 2, 27)
    If pid <= 0 Or task = "" Then Fail "前回の処理の状態を確認できません。"
    For Each item In GetObject("winmgmts:\\.\root\cimv2").ExecQuery("SELECT CommandLine FROM Win32_Process WHERE ProcessId=" & pid)
        If IsNull(item.CommandLine) Then Fail "前回の処理が実行中か確認できません。"
        Working = InStr(1, CStr(item.CommandLine), task, vbTextCompare) > 0
    Next item
End Function

Public Function API_AdvancedRun() As String
    Dim s As Worksheet, fs As Object, kind As String, script As String, py As String, out As String, files As Variant
    Dim command As String, pid As Double, hash1 As String, hash2 As String
    On Error GoTo Failed
    Set s = WS("解析ツール"): Set fs = CreateObject("Scripting.FileSystemObject")
    If Working(s) Then Fail "前の計算が進行中です。「結果を更新」で確認してください。"
    AdvancedChanged
    s.Range("AA1:AA6").ClearContents
    kind = SelectedAnalysis(): py = TextAt(s, 5, 5)
    If LCase$(fs.GetFileName(py)) <> "python.exe" Or Not fs.FileExists(py) Then Fail "使用する python.exe を選択してください。"
    If Mid$(py, 2, 2) <> ":\" And Left$(py, 2) <> "\\" Then Fail "Python の絶対パスを指定してください。"
    script = ThisWorkbook.Path & "\tools\exssas\excel_analysis.py"
    If Not fs.FileExists(script) Then Fail "同梱の tools、source、outputs をブックと同じ場所へ展開してください。"
    files = AdvancedFiles(s, kind)
    hash1 = InputDigest(CStr(files(0))): hash2 = InputDigest(CStr(files(1)))
    out = ThisWorkbook.Path & "\results"
    If Not fs.FolderExists(out) Then fs.CreateFolder out
    out = out & "\" & kind & "_" & Format$(Now, "yyyymmdd_hhnnss") & "_" & CStr(CLng(Timer * 100))
    If fs.FolderExists(out) Then Fail "同名の結果があります。少し待って再実行してください。"
    command = EXQuote(py) & " -X utf8 " & EXQuote(script) & " " & kind & " --out " & EXQuote(out) & " --input " & EXQuote(CStr(files(0)))
    If Len(files(1)) > 0 Then command = command & " --model " & EXQuote(CStr(files(1)))
    s.Range("AA1").Value2 = AdvancedKey(s): s.Range("AA2").Value2 = out
    s.Range("AA5").Value2 = hash1: s.Range("AA6").Value2 = hash2
    pid = VBA.Shell(command, vbHide)
    s.Range("AA4").Value2 = pid: s.Range("AA3").Value2 = "RUNNING"
    s.Range("E29").Value2 = out
    s.Range("B11").Value2 = "計算中    /    しばらく待って「結果を更新」を押してください。"
    API_AdvancedRun = "OK: " & out
    Exit Function
Failed:
    API_AdvancedRun = "ERROR: " & Err.Description
    If Not s Is Nothing Then s.Range("B11").Value2 = API_AdvancedRun
End Function

Private Function MetricNumber(ByVal text As String) As Double
    Dim value As Variant: value = BEMEXSSASNumber(text)
    If Not value(0) Then Fail "グラフの数値を読み込めません。"
    MetricNumber = value(1)
End Function

Private Sub AdvancedPlot(ByVal s As Worksheet, ByVal file As String)
    Dim stream As Object, fs As Object, row As Variant, axis As Variant, i As Long, graph As ChartObject, curve As Series
    Set fs = CreateObject("Scripting.FileSystemObject")
    If Not fs.FileExists(file) Then Exit Sub
    Set stream = fs.OpenTextFile(file, 1, False, -1)
    axis = Split(stream.ReadLine, vbTab)
    If UBound(axis) <> 1 Then Fail "グラフの軸名を確認してください。"
    s.Range("AB1:AC201").ClearContents
    Do While Not stream.AtEndOfStream
        row = Split(stream.ReadLine, vbTab): i = i + 1
        If UBound(row) <> 1 Or i > 201 Then Fail "グラフデータの形式を確認してください。"
        s.Cells(i, 28).Value2 = MetricNumber(CStr(row(0)))
        s.Cells(i, 29).Value2 = MetricNumber(CStr(row(1)))
    Loop
    stream.Close
    If i = 0 Then Exit Sub
    With s.Range("I13:P27")
        Set graph = s.ChartObjects.Add(.Left, .Top, .Width, .Height)
    End With
    With graph.Chart
        .ChartType = xlXYScatterLines: .PlotVisibleOnly = False
        Do While .SeriesCollection.Count > 0
            .SeriesCollection(1).Delete
        Loop
        Set curve = .SeriesCollection.NewSeries
        curve.XValues = s.Range("AB1").Resize(i, 1): curve.Values = s.Range("AC1").Resize(i, 1)
        curve.Format.Line.ForeColor.RGB = RGB(0, 107, 108): curve.Format.Line.Weight = 1.7
        curve.MarkerStyle = xlMarkerStyleCircle: curve.MarkerSize = 5
        curve.MarkerForegroundColor = RGB(0, 107, 108): curve.MarkerBackgroundColor = RGB(0, 107, 108)
        If SelectedAnalysis() = "stability" Or SelectedAnalysis() = "plate" Or SelectedAnalysis() = "structure" Then curve.Format.Line.Visible = msoFalse
        .HasLegend = False: .HasTitle = True: .ChartTitle.Text = CStr(axis(1))
        .Axes(xlCategory).HasTitle = True: .Axes(xlCategory).AxisTitle.Text = CStr(axis(0))
        .Axes(xlCategory).TickLabelPosition = xlTickLabelPositionLow: .Axes(xlValue).TickLabelPosition = xlTickLabelPositionLow
        .ChartArea.Font.Name = "Yu Gothic": .ChartArea.Font.Size = 10: .ChartArea.Format.Line.Visible = msoFalse
    End With
End Sub

Public Function API_AdvancedRefresh() As String
    Dim s As Worksheet, fs As Object, kind As String, folder As String, stream As Object, row As Variant, files As Variant
    Dim i As Long, value As Variant, status As String, hash1 As String, hash2 As String, msg As String
    On Error GoTo Failed
    Set s = WS("解析ツール"): Set fs = CreateObject("Scripting.FileSystemObject")
    AdvancedChanged
    If AdvancedKey(s) <> CStr(s.Range("AA1").Value2) Then Fail "入力が異なります。解析を実行してください。"
    kind = SelectedAnalysis(): folder = TextAt(s, 2, 27)
    If folder = "" Then Fail "先に解析を実行してください。"
    s.Range("E29").Value2 = folder
    If Not fs.FileExists(folder & "\analysis.tsv") Then
        If Working(s) Then
            s.Range("B11").Value2 = "計算中    /    数秒後にもう一度更新してください。"
            API_AdvancedRefresh = "WAIT": Exit Function
        End If
        s.Range("AA3").Value2 = "FAILED"
        Fail "処理が終了し、結果が見つかりません。Python とライブラリを確認してください。"
    End If
    Set stream = fs.OpenTextFile(folder & "\analysis.tsv", 1, False, -1)
    row = Split(stream.ReadLine, vbTab)
    If UBound(row) <> 2 Or row(0) <> "status" Then Fail "結果形式が不正です。"
    status = CStr(row(1))
    If stream.ReadLine <> "analysis" & vbTab & kind & vbTab Then Fail "解析の種類が一致しません。"
    row = Split(stream.ReadLine, vbTab)
    If status = "ERROR" Then Fail "計算失敗    /    " & CStr(row(1))
    If status <> "OK" Or UBound(row) <> 2 Or row(0) <> "sha256" Then Fail "結果の照合情報がありません。"
    files = AdvancedFiles(s, kind)
    hash1 = InputDigest(CStr(files(0))): hash2 = InputDigest(CStr(files(1)))
    If row(1) <> hash1 Or row(2) <> hash2 Or hash1 <> TextAt(s, 5, 27) Or hash2 <> TextAt(s, 6, 27) Then Fail "入力ファイルが変更されました。再計算してください。"
    i = 13
    Do While Not stream.AtEndOfStream
        row = Split(stream.ReadLine, vbTab): i = i + 1
        If UBound(row) <> 2 Or i > 27 Then Fail "集計表の形式が不正です。"
        s.Cells(i, 2).Value2 = CStr(row(0)): s.Cells(i, 7).Value2 = CStr(row(2))
        value = BEMEXSSASNumber(CStr(row(1)))
        With s.Cells(i, 5)
            If value(0) Then
                .NumberFormat = "0.0#####"
                If Abs(CDbl(value(1)) - Round(CDbl(value(1)), 0)) < 0.0000001 Then .NumberFormat = "0"
                If Abs(CDbl(value(1))) < 0.0001 And CDbl(value(1)) <> 0 Then .NumberFormat = "0.000E+00"
                .Value2 = CDbl(value(1))
            Else
                .NumberFormat = "@": .Value2 = CStr(row(1))
            End If
        End With
    Loop
    stream.Close
    If i = 13 Or Not fs.FileExists(folder & "\result.json") Then Fail "結果の数値がありません。"
    AdvancedPlot s, folder & "\profile.tsv"
    s.Range("AA3").Value2 = "FINISHED"
    s.Range("B11").Value2 = "計算完了    /    " & TextAt(s, 4, 5) & "    /    " & IIf(TextAt(s, 6, 5) = "", "同梱の解析条件", "指定した解析条件") & "    /    入力ファイル照合済み"
    API_AdvancedRefresh = "OK: " & folder
    Exit Function
Failed:
    msg = Err.Description
    On Error Resume Next
    If Not stream Is Nothing Then stream.Close
    AdvancedChanged
    s.Range("E29").Value2 = folder
    s.Range("B11").Value2 = "ERROR: " & msg
    API_AdvancedRefresh = "ERROR: " & msg
End Function

Public Sub BA_Run()
    Dim result As String
    result = API_AdvancedRun()
End Sub
Public Sub BA_Refresh()
    Dim result As String
    result = API_AdvancedRefresh()
End Sub
Public Sub BA_PDF()
    Dim file As Variant, fs As Object
    If Left$(API_AdvancedRefresh(), 3) <> "OK:" Then Exit Sub
    file = Application.GetSaveAsFilename("BEM_" & SelectedAnalysis() & "_" & Format$(Now, "yyyymmdd_hhnnss") & ".pdf", "PDF (*.pdf),*.pdf")
    If VarType(file) = vbBoolean Then Exit Sub
    Set fs = CreateObject("Scripting.FileSystemObject")
    If fs.FileExists(file) Or LCase$(fs.GetExtensionName(file)) <> "pdf" Then
        MsgBox "未使用の PDF ファイル名を指定してください。", vbExclamation: Exit Sub
    End If
    WS("解析ツール").ExportAsFixedFormat xlTypePDF, CStr(file), xlQualityStandard, False, False
End Sub
