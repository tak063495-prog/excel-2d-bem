Attribute VB_Name = "BEM_EXSSAS"
Option Explicit

Private Function EXSheet() As Worksheet
    Set EXSheet = ThisWorkbook.Worksheets("EXSSAS安全率")
End Function

Private Function EXQuote(ByVal value As String) As String
    If InStr(value, Chr$(34)) Or InStr(value, vbCr) Or InStr(value, vbLf) Then Err.Raise 5, , "パスに引用符・改行は使用できません。"
    EXQuote = Chr$(34) & value & Chr$(34)
End Function

Private Function EXKey() As String
    Dim r As Long
    For r = 6 To 15: EXKey = EXKey & CStr(EXSheet.Cells(r, 3).Value2) & vbLf: Next r
End Function

Public Sub BEMEXSSASSetup()
    Dim s As Worksheet, i As Long, labels As Variant, values As Variant, b As Shape
    On Error Resume Next: Set s = EXSheet(): On Error GoTo 0
    If Not s Is Nothing Then Exit Sub
    Set s = ThisWorkbook.Worksheets.Add(Before:=ThisWorkbook.Worksheets(1)): s.Name = "EXSSAS安全率"
    s.Cells.Font.Name = ThisWorkbook.Worksheets("操作").Range("B5").Font.Name: s.Cells.Font.Size = 10
    s.Columns("A").ColumnWidth = 2: s.Columns("B").ColumnWidth = 27: s.Columns("C").ColumnWidth = 78
    s.Columns("D").ColumnWidth = 24: s.Columns("Z").Hidden = True
    s.Range("B2").Value2 = "EXSSAS条件の安全率（弾塑性BEM）": s.Range("B2").Font.Size = 14
    s.Range("B2:D2").Borders(xlEdgeBottom).LineStyle = xlContinuous
    s.Range("B3").Value2 = s.Name
    s.Range("B4:D4").Merge: s.Range("B4").Value2 = "追加機能にはPythonと同梱パッケージが必要です。水位範囲外は水圧0、E・νは仮定値、せん断ψ=0°。"
    s.Range("B4").WrapText = True: s.Rows(4).RowHeight = 45
    labels = Array("元のEXSSASブック", "Python実行ファイル", "ヤング率 E [kPa]", "ポアソン比 ν", "試行する強度低減率 Fs", "境界パネル長 [m]", "塑性セル最大面積 [m^2]", "c=0層の最大面積 [m^2]", "未知数上限")
    values = Array("", Environ$("LOCALAPPDATA") & "\Programs\Python\Python313\python.exe", 10000#, 0.3, 1.15, 3#, 40#, 2#, 8000)
    For i = 0 To UBound(labels)
        s.Cells(i + 6, 2).Value2 = labels(i): s.Cells(i + 6, 3).Value2 = values(i)
    Next i
    s.Range("B15").Value2 = "盛土1表層セル [m^2]": s.Range("C15").Value2 = 0.005
    s.Range("C6:C15").Font.Color = RGB(0, 0, 255): s.Range("C6:C15").Interior.Color = RGB(255, 249, 225)
    labels = Array("計算状態", "安全率の推定値", "収束した試行Fs", "表層の解析上限", "推定区間の幅", "結果の扱い", "結果フォルダ", "元入力のSHA-256")
    For i = 0 To UBound(labels): s.Cells(i + 18, 2).Value2 = labels(i): Next i
    s.Range("C19:C22").NumberFormat = "0.000000"
    s.Range("C23:C25").WrapText = True: s.Rows("23:25").RowHeight = 42: s.Rows(23).RowHeight = 72
    s.Range("C18").Value2 = "未解析"
    s.Range("B27:D28").Merge: s.Range("B27").Value2 = "推定区間の下端は数値的な収束試行です。厳密な下界ではありません。上端は乾燥したc=0自由面の解析上限で、非収束・破壊の試行ではありません。セル間の強度超過とメッシュ依存を別途確認してください。"
    s.Range("B27").WrapText = True: s.Rows("27:28").RowHeight = 27
    s.Range("B29:D29").Merge: s.Range("B29").Value2 = "表層は材料5の表面から深さ0.1 m。表層セル0で帯なし。メモリ予算4096 MB、未知数上限も適用します。": s.Range("B29").WrapText = True: s.Rows(29).RowHeight = 30
    Set b = s.Shapes.AddShape(1, s.Range("B16").Left, s.Range("B16").Top, 160, 25)
    b.TextFrame.Characters.Text = "安全率を計算（Python）": b.OnAction = "'" & Replace(ThisWorkbook.Name, "'", "''") & "'!BEMEXSSASRun"
    Set b = s.Shapes.AddShape(1, s.Range("C16").Left, s.Range("C16").Top, 145, 25)
    b.TextFrame.Characters.Text = "結果を更新": b.OnAction = "'" & Replace(ThisWorkbook.Name, "'", "''") & "'!BEMEXSSASRefresh"
End Sub

Public Sub BEMEXSSASChanged()
    EXSheet.Range("C19:C25").ClearContents
    EXSheet.Range("C18").Value2 = "入力変更・再計算が必要"
End Sub

Public Sub BEMEXSSASRun()
    Dim s As Worksheet, fso As Object, shell As Object, script As String, folder As String, command As String, r As Long, names As Variant, x As Double
    On Error GoTo Failed
    Set s = EXSheet(): Set fso = CreateObject("Scripting.FileSystemObject")
    If s.Range("Z3").Value2 = "RUNNING" Then
        If Not fso.FileExists(CStr(s.Range("Z2").Value2) & "\excel_summary.tsv") Then Err.Raise 5, , "前の計算が進行中です。結果更新で確認してください。"
    End If
    If Not fso.FileExists(CStr(s.Range("C6").Value2)) Then Err.Raise 5, , "元のEXSSASブックを指定してください。"
    If Not fso.FileExists(CStr(s.Range("C7").Value2)) Then Err.Raise 5, , "Python実行ファイルがありません。"
    For r = 8 To 15
        If Not IsNumeric(s.Cells(r, 3).Value2) Then Err.Raise 5, , "数値条件を確認してください。"
        x = CDbl(s.Cells(r, 3).Value2)
        If r = 9 Then
            If x <= -1 Or x >= 0.5 Then Err.Raise 5, , "νは-1より大きく0.5未満で指定してください。"
        ElseIf r = 15 Then
            If x < 0 Then Err.Raise 5, , "表層セルの面積は0以上で指定してください。"
        Else
            If x <= 0 Then Err.Raise 5, , "E・Fs・分割条件・上限は正数が必要です。"
        End If
    Next r
    If s.Range("C14").Value2 <> Fix(s.Range("C14").Value2) Then Err.Raise 5, , "未知数上限には整数を指定してください。"
    script = ThisWorkbook.Path & "\tools\exssas\excel_runner.py"
    If Not fso.FileExists(script) Then Err.Raise 5, , "同梱のtools・sourceフォルダをブックと同じ場所へ展開してください。"
    folder = ThisWorkbook.Path & "\results"
    If Not fso.FolderExists(folder) Then fso.CreateFolder folder
    folder = folder & "\exssas_" & Format$(Now, "yyyymmdd_hhnnss") & "_" & CStr(CLng(Timer * 100))
    command = EXQuote(CStr(s.Range("C7").Value2)) & " " & EXQuote(script) & " " & EXQuote(CStr(s.Range("C6").Value2)) & " --out " & EXQuote(folder) & " --global-interval --memory-mb 4096"
    names = Array(" --young ", " --poisson ", " --fs ", " --spacing ", " --cell-area ", " --cohesionless-cell-area ", " --max-unknowns ")
    For r = 8 To 14: command = command & names(r - 8) & RoundTripNumber(CDbl(s.Cells(r, 3).Value2)): Next r
    If s.Range("C15").Value2 > 0 Then command = command & " --surface-layer 5 --surface-depth .1 --surface-area " & RoundTripNumber(CDbl(s.Range("C15").Value2))
    BEMEXSSASChanged
    s.Range("Z1").Value2 = EXKey(): s.Range("Z2").Value2 = folder: s.Range("Z3").Value2 = "RUNNING"
    Set shell = CreateObject("WScript.Shell"): shell.Run command, 0, False
    s.Range("C18").Value2 = "計算中：数分～数十分後に結果更新を押してください。": s.Range("C24").Value2 = folder
    Exit Sub
Failed:
    MsgBox Err.Description, vbExclamation, "EXSSAS安全率"
End Sub

Public Sub BEMEXSSASRefresh()
    Dim s As Worksheet, fso As Object, stream As Object, line As String, parts As Variant, result As Object, path As String, names As Variant, i As Long
    On Error GoTo Failed
    Set s = EXSheet(): Set fso = CreateObject("Scripting.FileSystemObject")
    If EXKey() <> CStr(s.Range("Z1").Value2) Then Err.Raise 5, , "入力が計算時と異なります。再計算してください。"
    path = CStr(s.Range("Z2").Value2) & "\excel_summary.tsv"
    If Not fso.FileExists(path) Then s.Range("C18").Value2 = "計算中（結果ファイル待ち）": Exit Sub
    Set result = CreateObject("Scripting.Dictionary"): Set stream = fso.OpenTextFile(path, 1, False, -1)
    Do While Not stream.AtEndOfStream
        line = stream.ReadLine: parts = Split(line, vbTab, 2)
        If UBound(parts) = 1 Then result(parts(0)) = parts(1)
    Loop
    stream.Close
    s.Range("Z3").Value2 = "FINISHED": s.Range("C18").Value2 = result("status")
    names = Array("estimate", "passing", "upper", "width")
    For i = 0 To 3
        If result(names(i)) <> "" Then s.Cells(19 + i, 3).Value2 = Val(result(names(i))) Else s.Cells(19 + i, 3).ClearContents
    Next i
    s.Range("C23").Value2 = "メッシュ検証が必要な推定値。厳密な全体最小安全率・物理破壊の確定値ではありません。 " & result("interpretation")
    If result.Exists("flow_model") Then s.Range("C23").Value2 = result("flow_model") & vbLf & s.Range("C23").Value2
    s.Range("C24").Value2 = CStr(s.Range("Z2").Value2): s.Range("C25").Value2 = result("source_sha256")
    Exit Sub
Failed:
    MsgBox Err.Description, vbExclamation, "EXSSAS安全率"
End Sub
