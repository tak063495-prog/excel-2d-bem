Attribute VB_Name = "BEM_EXSSAS"
Option Explicit

' Windows Excel (VBA7). Read the file directly, without launching an external command.
Private Declare PtrSafe Function CryptAcquireContextW Lib "advapi32.dll" (ByRef provider As LongPtr, ByVal container As LongPtr, ByVal name As LongPtr, ByVal kind As Long, ByVal flags As Long) As Long
Private Declare PtrSafe Function CryptCreateHash Lib "advapi32.dll" (ByVal provider As LongPtr, ByVal algorithm As Long, ByVal key As LongPtr, ByVal flags As Long, ByRef handle As LongPtr) As Long
Private Declare PtrSafe Function CryptHashData Lib "advapi32.dll" (ByVal handle As LongPtr, ByRef data As Byte, ByVal size As Long, ByVal flags As Long) As Long
Private Declare PtrSafe Function CryptGetHashParam Lib "advapi32.dll" (ByVal handle As LongPtr, ByVal param As Long, ByRef data As Byte, ByRef size As Long, ByVal flags As Long) As Long
Private Declare PtrSafe Function CryptDestroyHash Lib "advapi32.dll" (ByVal handle As LongPtr) As Long
Private Declare PtrSafe Function CryptReleaseContext Lib "advapi32.dll" (ByVal provider As LongPtr, ByVal flags As Long) As Long

Public Function EXSourceHash(ByVal path As String) As String
    Dim provider As LongPtr, handle As LongPtr, fileNo As Integer, opened As Boolean
    Dim chunk() As Byte, digest(0 To 31) As Byte, remaining As Long, n As Long, i As Long, answer As String
    On Error GoTo Cleanup
    If CryptAcquireContextW(provider, 0, 0, 24, &HF0000000) = 0 Then GoTo Cleanup
    If CryptCreateHash(provider, &H800C&, 0, 0, handle) = 0 Then GoTo Cleanup
    fileNo = FreeFile
    Open path For Binary Access Read Lock Write As #fileNo
    opened = True: remaining = LOF(fileNo)
    Do While remaining > 0
        n = remaining: If n > 65536 Then n = 65536
        ReDim chunk(0 To n - 1): Get #fileNo, , chunk
        If CryptHashData(handle, chunk(0), n, 0) = 0 Then GoTo Cleanup
        remaining = remaining - n
    Loop
    n = 32
    If CryptGetHashParam(handle, 2, digest(0), n, 0) = 0 Or n <> 32 Then GoTo Cleanup
    For i = 0 To 31: answer = answer & Right$("0" & Hex$(digest(i)), 2): Next i
    EXSourceHash = LCase$(answer)
Cleanup:
    On Error Resume Next
    If opened Then Close #fileNo
    If handle <> 0 Then CryptDestroyHash handle
    If provider <> 0 Then CryptReleaseContext provider, 0
End Function

Public Function EXRunnerActive() As Boolean
    Dim pid As Long, process As Object, task As String
    On Error GoTo Unknown
    If EXSheet.Range("Z3").Value2 <> "RUNNING" Then Exit Function
    pid = CLng(EXSheet.Range("Z4").Value2)
    task = CreateObject("Scripting.FileSystemObject").GetFileName(EXResultPath())
    If pid < 1 Or Len(task) = 0 Then GoTo Unknown
    For Each process In GetObject("winmgmts:\\.\root\cimv2").ExecQuery("SELECT CommandLine FROM Win32_Process WHERE ProcessId=" & pid)
        If IsNull(process.CommandLine) Then GoTo Unknown
        EXRunnerActive = InStr(1, CStr(process.CommandLine), task, vbTextCompare) > 0
    Next process
    Exit Function
Unknown:
    Err.Raise 5, , "前の計算の実行状態を確認できません。Windowsのプロセスを確認してください。"
End Function

Private Function EXSheet() As Worksheet
    Set EXSheet = ThisWorkbook.Worksheets("EXSSAS安全率")
End Function

Private Function EXQuote(ByVal value As String) As String
    If InStr(value, Chr$(34)) Or InStr(value, vbCr) Or InStr(value, vbLf) Then Err.Raise 5, , "パスに引用符・改行は使用できません。"
    EXQuote = Chr$(34) & value & Chr$(34)
End Function

Private Function EXKey() As String
    Dim r As Long, c As Long, data As Variant
    data = EXSheet.Range("F5:I24").Value2
    For r = 1 To 20
        For c = 1 To 4: EXKey = EXKey & CStr(data(r, c)) & vbLf: Next c
    Next r
    For r = 5 To 15: EXKey = EXKey & CStr(EXSheet.Cells(r, 3).Value2) & vbLf: Next r
    EXKey = EXKey & CStr(EXSheet.Range("D10").Value2) & vbLf
    EXKey = EXKey & CStr(EXSheet.Range("D13").Value2) & vbLf & CStr(EXSheet.Range("D15").Value2) & vbLf
End Function

Public Function BEMEXSSASInputKey() As String
    BEMEXSSASInputKey = EXKey()
End Function

Private Function EXResultPath() As String
    Dim saved As String: saved = CStr(EXSheet.Range("Z2").Value2)
    If Len(saved) = 0 Then Err.Raise 5, , "結果フォルダが未設定です。"
    If InStr(saved, ":") = 0 And Left$(saved, 2) <> "\\" Then saved = ThisWorkbook.Path & "\" & saved
    EXResultPath = saved
End Function

Public Function BEMEXSSASNumber(ByVal text As String) As Variant
    Dim i As Long, digits As Long, n As Long, c As String
    On Error GoTo Invalid
    text = Trim$(text): n = Len(text): i = 1
    If n = 0 Then GoTo Invalid
    c = Mid$(text, i, 1): If c = "+" Or c = "-" Then i = i + 1
    Do While i <= n
        c = Mid$(text, i, 1): If c < "0" Or c > "9" Then Exit Do
        digits = digits + 1: i = i + 1
    Loop
    If Mid$(text, i, 1) = "." Then
        i = i + 1
        Do While i <= n
            c = Mid$(text, i, 1): If c < "0" Or c > "9" Then Exit Do
            digits = digits + 1: i = i + 1
        Loop
    End If
    If digits = 0 Then GoTo Invalid
    c = Mid$(text, i, 1)
    If c = "e" Or c = "E" Then
        i = i + 1: digits = 0: c = Mid$(text, i, 1)
        If c = "+" Or c = "-" Then i = i + 1
        Do While i <= n
            c = Mid$(text, i, 1): If c < "0" Or c > "9" Then Exit Do
            digits = digits + 1: i = i + 1
        Loop
        If digits = 0 Then GoTo Invalid
    End If
    If i <= n Then GoTo Invalid
    BEMEXSSASNumber = Array(True, Val(text)): Exit Function
Invalid:
    BEMEXSSASNumber = Array(False, 0#)
End Function

Public Sub BEMEXSSASSetup()
    Dim s As Worksheet, i As Long, labels As Variant, values As Variant, b As Shape
    On Error Resume Next: Set s = EXSheet(): On Error GoTo 0
    If Not s Is Nothing Then Exit Sub
    Set s = ThisWorkbook.Worksheets.Add(Before:=ThisWorkbook.Worksheets(1)): s.Name = "EXSSAS安全率"
    s.Range("B2:D30").Font.Name = ThisWorkbook.Worksheets("操作").Range("B5").Font.Name: s.Range("B2:D30").Font.Size = 10
    s.Rows("1:30").RowHeight = 15: s.Rows(2).RowHeight = 24
    s.Range("B2:D30").VerticalAlignment = xlCenter
    s.Columns("A").ColumnWidth = 2: s.Columns("B").ColumnWidth = 27: s.Columns("C").ColumnWidth = 78
    s.Columns("D").ColumnWidth = 24: s.Columns("Z").Hidden = True
    s.Range("B2:D2").Merge
    s.Range("B2").Value2 = "EXSSAS条件の安全率（弾塑性BEM）": s.Range("B2").Font.Size = 14
    s.Range("B2").Font.Bold = True: s.Range("B2").Font.Color = RGB(35, 65, 100)
    s.Range("B2:D2").Borders(xlEdgeBottom).LineStyle = xlContinuous
    s.Range("B3").Value2 = "層ごとの上書きは右の表へ"
    s.Columns("E").ColumnWidth = 2: s.Columns("F").ColumnWidth = 10
    s.Columns("G:I").ColumnWidth = 15
    s.Range("F2:I2").Merge: s.Range("F2").Value2 = "層別材料  |  空欄は共通条件を使用"
    s.Range("F3:I3").Merge: s.Range("F3").Value2 = "材料番号は元の SOIL 順。既定の ψ は 0 度。"
    s.Range("F4:I4").Value2 = Array("材料", "E [kPa]", "ν", "ψ [度]")
    s.Range("F2:I2,F4:I4").Interior.Color = RGB(22, 78, 96)
    s.Range("F2:I2,F4:I4").Font.Color = vbWhite: s.Range("F2:I2,F4:I4").Font.Bold = True
    s.Range("F5:F24").Interior.Color = RGB(235, 243, 245)
    s.Range("G5:I24").Interior.Color = RGB(255, 249, 225): s.Range("G5:I24").Font.Color = RGB(0, 60, 170)
    For i = 1 To 20: s.Cells(4 + i, 6).Value2 = i: Next i
    s.Range("F25:I25").Merge: s.Range("F25").Value2 = "direct  0 ≦ ψ ≦ φ    ／    davis  ψ = 0 のみ"
    s.Range("B5").Value2 = "比較の流れ則": s.Range("C5").Value2 = "direct"
    s.Range("C5").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, "direct,davis"
    s.Range("C5").HorizontalAlignment = xlCenter: s.Range("C5").Borders.LineStyle = xlDot
    s.Range("D9").Value2 = "推定幅の上限": s.Range("D10").Value2 = 0.005: s.Range("D10").NumberFormat = "0.000000"
    s.Range("D10").Font.Color = RGB(0, 0, 255): s.Range("D10").Interior.Color = RGB(255, 249, 225)
    labels = Array("元のEXSSASブック", "Python実行ファイル", "仮定 E [kPa]", "仮定 ν", "試行する強度低減率 Fs", "境界パネル長 [m]", "塑性セル最大面積 [m^2]", "c=0層の面積 [m^2]（0=共通）", "未知数上限")
    values = Array("", Environ$("LOCALAPPDATA") & "\Programs\Python\Python313\python.exe", 10000#, 0.3, 1.15, 3#, 40#, 2#, 8000)
    For i = 0 To UBound(labels)
        s.Cells(i + 6, 2).Value2 = labels(i): s.Cells(i + 6, 3).Value2 = values(i)
    Next i
    s.Range("B15").Value2 = "表層セル面積 [m^2]（0=なし）": s.Range("C15").Value2 = 0
    s.Range("D12").Value2 = "表層 材料番号": s.Range("D13").Value2 = 1
    s.Range("D14").Value2 = "表層 深さ [m]": s.Range("D15").Value2 = 0.1
    s.Range("D13,D15").Font.Color = RGB(0, 0, 255): s.Range("D13,D15").Interior.Color = RGB(255, 249, 225)
    s.Range("C5:C15").Font.Color = RGB(0, 0, 255): s.Range("C5:C15").Interior.Color = RGB(255, 249, 225)
    s.Range("C8:C15").HorizontalAlignment = xlRight: s.Range("D10").HorizontalAlignment = xlRight
    labels = Array("計算状態", "安全率の推定値", "推定区間の下端", "表層の解析上限", "推定区間の幅", "結果の扱い", "結果フォルダ", "元入力のSHA-256")
    For i = 0 To UBound(labels): s.Cells(i + 18, 2).Value2 = labels(i): Next i
    s.Range("C19:C22").NumberFormat = "0.000000"
    s.Range("C19:C22").HorizontalAlignment = xlRight: s.Range("C19").Font.Bold = True
    s.Range("B19:C19").Borders(xlEdgeBottom).LineStyle = xlContinuous
    s.Range("C23:C25").WrapText = True
    s.Range("C18").Value2 = "未解析"
    s.Range("B27").Value2 = "実行環境": s.Range("C27").Value2 = "Python・同梱パッケージが必要です。標準の「操作」シートとは入力を共有しません。"
    s.Range("B28").Value2 = "地下水": s.Range("C28").Value2 = "元の水位線の範囲外は水圧0。"
    s.Range("B29").Value2 = "表層の分割": s.Range("C29").Value2 = "C15が正のときはD13の材料をD15の深さまで細分化します。メモリ予算4096 MB。"
    s.Range("B30").Value2 = "流れ則": s.Range("C30").Value2 = "direct=層別ψ、既定0。c=ψ=0は引張頂点補完。davis=ψ0を関連流れへ換算した近似。"
    s.Range("C27:C30").WrapText = True: s.Rows("27:30").AutoFit
    s.Activate: ActiveWindow.DisplayGridlines = False
    With s.PageSetup
        .PrintArea = "$B$2:$I$30": .Orientation = xlLandscape
        .Zoom = False: .FitToPagesWide = 1: .FitToPagesTall = False
        .LeftMargin = Application.InchesToPoints(0.25): .RightMargin = Application.InchesToPoints(0.25)
        .TopMargin = Application.InchesToPoints(0.25): .BottomMargin = Application.InchesToPoints(0.25)
    End With
    Set b = s.Shapes.AddShape(1, s.Range("B16").Left, s.Range("B16").Top, 160, 25)
    b.TextFrame.Characters.Text = "安全率を計算（Python）": b.OnAction = "'" & Replace(ThisWorkbook.Name, "'", "''") & "'!BEMEXSSASRun"
    Set b = s.Shapes.AddShape(1, s.Range("C16").Left, s.Range("C16").Top, 145, 25)
    b.TextFrame.Characters.Text = "結果を更新": b.OnAction = "'" & Replace(ThisWorkbook.Name, "'", "''") & "'!BEMEXSSASRefresh"
End Sub
Public Sub BEMEXSSASChanged()
    EXSheet.Range("C19:C25").ClearContents
    EXSheet.Range("C18").Value2 = "入力変更・再計算が必要"
End Sub

Public Function EXLayerArgs() As String
    Dim s As Worksheet, r As Long, c As Long, entry As String, x As Double, used As Boolean
    Set s = EXSheet()
    For r = 5 To 24
        If NumberAt(s, r, 6) <> r - 4 Then Err.Raise 5, , "材料番号はF5から1～20の順で入力してください。"
        entry = CStr(r - 4): used = False
        For c = 7 To 9
            entry = entry & ","
            If TextAt(s, r, c) <> "" Then
                x = NumberAt(s, r, c)
                If (c = 7 And x <= 0) Or (c = 8 And (x <= -1 Or x >= 0.5)) Or (c = 9 And (x < 0 Or x >= 90)) Then Err.Raise 5, , "層別材料 行" & r & " の範囲が不正です。"
                If c = 9 And x <> 0 And LCase$(Trim$(CStr(s.Range("C5").Value2))) = "davis" Then Err.Raise 5, , "davisでは各層のダイレイタンシー角を0にしてください。"
                entry = entry & RoundTripNumber(x): used = True
            End If
        Next c
        If used Then EXLayerArgs = EXLayerArgs & " --layer " & entry
    Next r
End Function

Public Sub BEMEXSSASRun()
    Dim s As Worksheet, fso As Object, pid As Double, script As String, folder As String, command As String, r As Long, names As Variant, x As Double, flow As String
    On Error GoTo Failed
    Set s = EXSheet(): Set fso = CreateObject("Scripting.FileSystemObject")
    flow = LCase$(Trim$(CStr(s.Range("C5").Value2)))
    If flow <> "direct" And flow <> "davis" Then Err.Raise 5, , "流れ則はdirectまたはdavisを選択してください。"
    If Not IsNumeric(s.Range("D10").Value2) Then Err.Raise 5, , "推定幅の上限は正数を指定してください。"
    If CDbl(s.Range("D10").Value2) <= 0 Then Err.Raise 5, , "推定幅の上限は正数を指定してください。"
    If s.Range("Z3").Value2 = "RUNNING" Then
        If Not fso.FileExists(EXResultPath() & "\excel_summary.tsv") Then
            If EXRunnerActive() Then Err.Raise 5, , "前の計算が進行中です。結果更新で確認してください。"
            s.Range("Z3").Value2 = "FAILED"
            s.Range("C18").Value2 = "前回の計算が異常終了しました。再計算できます。"
        End If
    End If
    If Not fso.FileExists(CStr(s.Range("C6").Value2)) Then Err.Raise 5, , "元のEXSSASブックを指定してください。"
    If Not fso.FileExists(CStr(s.Range("C7").Value2)) Then Err.Raise 5, , "Python実行ファイルがありません。"
    For r = 8 To 15
        If Not IsNumeric(s.Cells(r, 3).Value2) Then Err.Raise 5, , "数値条件を確認してください。"
        x = CDbl(s.Cells(r, 3).Value2)
        If r = 9 Then
            If x <= -1 Or x >= 0.5 Then Err.Raise 5, , "νは-1より大きく0.5未満で指定してください。"
        ElseIf r = 13 Or r = 15 Then
            If x < 0 Then Err.Raise 5, , "c=0層・表層セルの面積は0以上で指定してください。"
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
    command = command & " --flow " & flow & EXLayerArgs()
    command = command & " --interval-tolerance " & RoundTripNumber(CDbl(s.Range("D10").Value2))
    names = Array(" --young ", " --poisson ", " --fs ", " --spacing ", " --cell-area ", " --cohesionless-cell-area ", " --max-unknowns ")
    For r = 8 To 14
        If r <> 13 Or s.Cells(r, 3).Value2 > 0 Then command = command & names(r - 8) & RoundTripNumber(CDbl(s.Cells(r, 3).Value2))
    Next r
    If s.Range("C15").Value2 > 0 Then
        If Not IsNumeric(s.Range("D13").Value2) Or Not IsNumeric(s.Range("D15").Value2) Then Err.Raise 5, , "表層の材料番号と深さを入力してください。"
        x = CDbl(s.Range("D13").Value2)
        If x < 1 Or x > 20 Or x <> Fix(x) Or CDbl(s.Range("D15").Value2) <= 0 Then Err.Raise 5, , "表層には材料番号1～20と正の深さを指定してください。"
        command = command & " --surface-layer " & CLng(x) & " --surface-depth " & RoundTripNumber(CDbl(s.Range("D15").Value2))
        command = command & " --surface-area " & RoundTripNumber(CDbl(s.Range("C15").Value2))
    End If
    BEMEXSSASChanged
    s.Range("C29").Value2 = "C15が正のときはD13の材料をD15の深さまで細分化します。メモリ予算4096 MB。"
    s.Range("Z1").Value2 = EXKey(): s.Range("Z2").Value2 = "results\" & fso.GetFileName(folder): s.Range("Z3").Value2 = "FAILED"
    s.Range("C18").Value2 = "起動失敗・再計算できます。"
    pid = VBA.Shell(command, vbHide)
    If pid <= 0 Then Err.Raise 5, , "Pythonを起動できません。"
    s.Range("Z4").Value2 = pid: s.Range("Z3").Value2 = "RUNNING"
    s.Range("C18").Value2 = "計算中：数分～数十分後に結果更新を押してください。": s.Range("C24").Value2 = folder
    Exit Sub
Failed:
    MsgBox Err.Description, vbExclamation, "EXSSAS安全率"
End Sub

Public Sub BEMEXSSASRefresh()
    Dim s As Worksheet, fso As Object, stream As Object, line As String, parts As Variant, result As Object, path As String, names As Variant, i As Long
    Dim numbers(0 To 3) As Double, present(0 To 3) As Boolean, parsed As Variant, key As Variant, status As String, digest As String, message As String
    On Error GoTo Failed
    Set s = EXSheet(): Set fso = CreateObject("Scripting.FileSystemObject")
    If EXKey() <> CStr(s.Range("Z1").Value2) Then Err.Raise 5, , "入力が計算時と異なります。再計算してください。"
    s.Range("C19:C25").ClearContents: s.Range("C24").Value2 = EXResultPath()
    path = EXResultPath() & "\excel_summary.tsv"
    If Not fso.FileExists(path) Then
        If EXRunnerActive() Then
            s.Range("C18").Value2 = "計算中・結果ファイル待ち"
        Else
            s.Range("Z3").Value2 = "FAILED"
            s.Range("C18").Value2 = "計算プロセス終了・結果未生成。再計算してください。"
        End If
        Exit Sub
    End If
    Set result = CreateObject("Scripting.Dictionary"): Set stream = fso.OpenTextFile(path, 1, False, -1)
    Do While Not stream.AtEndOfStream
        line = stream.ReadLine: parts = Split(line, vbTab, 2)
        If UBound(parts) = 1 Then result(parts(0)) = parts(1)
    Loop
    stream.Close
    For Each key In Array("status", "estimate", "passing", "upper", "width", "source_sha256", "interpretation")
        If Not result.Exists(key) Then Err.Raise 5, , "結果ファイルの項目が不足しています。"
    Next key
    status = CStr(result("status"))
    If status <> "CONVERGED_CONTINUUM_ESTIMATE" And status <> "CONVERGED_FIXED_STRENGTH_TRIAL" And status <> "CONVERGED_SRM_ESTIMATE" And Left$(status, 11) <> "UNRESOLVED_" Then Err.Raise 5, , "結果状態が不正です。"
    names = Array("estimate", "passing", "upper", "width")
    For i = 0 To 3
        If result(names(i)) <> "" Then
            parsed = BEMEXSSASNumber(CStr(result(names(i))))
            If Not CBool(parsed(0)) Then Err.Raise 5, , "結果に有限数以外または不正な数値があります。"
            numbers(i) = CDbl(parsed(1)): present(i) = True
            If Left$(status, 11) = "UNRESOLVED_" Then Err.Raise 5, , "未完了の結果に安全率が含まれています。"
        End If
    Next i
    If status = "CONVERGED_CONTINUUM_ESTIMATE" Or status = "CONVERGED_SRM_ESTIMATE" Then
        For i = 0 To 3: If Not present(i) Then Err.Raise 5, , "推定区間の数値が不足しています。"
        Next i
        If numbers(0) <= 0 Or numbers(1) <= 0 Or numbers(2) < numbers(1) Or numbers(3) < 0 Then Err.Raise 5, , "推定区間が不正です。"
        If Abs(numbers(0) - (numbers(1) + numbers(2)) / 2) > 0.000000001 Or Abs(numbers(3) - (numbers(2) - numbers(1))) > 0.000000001 Then Err.Raise 5, , "推定区間の中点・幅が一致しません。"
        If numbers(3) > CDbl(s.Range("D10").Value2) + 0.000000001 Then Err.Raise 5, , "推定幅が指定値を超えています。"
    End If
    digest = LCase$(CStr(result("source_sha256")))
    If digest <> "" Then
        If Len(digest) <> 64 Then Err.Raise 5, , "入力ハッシュが不正です。"
        For i = 1 To Len(digest)
            If InStr("0123456789abcdef", Mid$(digest, i, 1)) = 0 Then Err.Raise 5, , "入力ハッシュが不正です。"
        Next i
    ElseIf Left$(status, 10) = "CONVERGED_" Then
        Err.Raise 5, , "入力ハッシュがありません。"
    End If
    Dim sourcePath As String, currentDigest As String, historical As Boolean
    sourcePath = CStr(s.Range("C6").Value2)
    If Left$(status, 10) = "CONVERGED_" Then
        If fso.FileExists(sourcePath) Then
            currentDigest = EXSourceHash(sourcePath)
            If currentDigest = "" Or currentDigest <> digest Then
                s.Range("Z3").Value2 = "STALE"
                s.Range("C18").Value2 = "元入力が変更されたか照合できません。再計算してください。"
                Exit Sub
            End If
        ElseIf CStr(s.Range("Z2").Value2) = "calculated_trial" Then
            historical = True
        Else
            s.Range("Z3").Value2 = "STALE"
            s.Range("C18").Value2 = "元入力が見つかりません。再計算してください。"
            Exit Sub
        End If
    End If
    s.Range("Z3").Value2 = "FINISHED": s.Range("C18").Value2 = status
    s.Range("B20").Value2 = "推定区間の下端"
    For i = 0 To 3: If present(i) Then s.Cells(19 + i, 3).Value2 = numbers(i)
    Next i
    s.Range("C23").Value2 = "収束試行と乾燥c0自由面の解析上限による推定。下端は厳密な下界ではありません。セル間の強度超過・メッシュ依存の確認が必要です。"
    If status = "CONVERGED_FIXED_STRENGTH_TRIAL" Then s.Range("C23").Value2 = "固定Fs試行は収束しました。指定幅の安全率推定区間は未取得です。"
    If Left$(status, 11) = "UNRESOLVED_" Then s.Range("C23").Value2 = "計算未完了・安全率未確定。 " & result("interpretation")
    If CStr(s.Range("C5").Value2) = "davis" Then s.Range("C23").Value2 = "Davis近似（ψ0の直接解析ではありません）。" & vbLf & s.Range("C23").Value2
    If status = "CONVERGED_SRM_ESTIMATE" Then s.Range("C23").Value2 = "強度低減の継続結果。独立Fs試行ボタンとは履歴が異なります。同梱手順の継続計算で再現してください。" & vbLf & s.Range("C23").Value2
    If result.Exists("bound_roundoff_adjusted") Then
        If result("bound_roundoff_adjusted") = "True" Then s.Range("C23").Value2 = s.Range("C23").Value2 & vbLf & "許容差内の上限超過は幅0として表示。実際の試行FsはC10と結果JSONに記録。"
    End If
    s.Range("C24").Value2 = EXResultPath(): s.Range("C25").Value2 = digest
    If historical Then
        s.Range("C18").Value2 = "保存試行（元入力未照合）"
        s.Range("C23").Value2 = "元のファイルがないため保存済み結果だけを表示しています。" & vbLf & s.Range("C23").Value2
    End If
    s.Rows("23:25").AutoFit
    Exit Sub
Failed:
    message = Err.Description
    On Error Resume Next
    If Not s Is Nothing Then s.Range("C19:C25").ClearContents: s.Range("C18").Value2 = "結果読込失敗"
    MsgBox message, vbExclamation, "EXSSAS安全率"
End Sub
