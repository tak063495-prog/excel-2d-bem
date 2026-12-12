Attribute VB_Name = "BEM_Accuracy"
Option Explicit

Public AccuracyJSON As String
Private Const tol As Double = 0.001
Private Const BAL_TOL As Double = 0.0001

Public Sub SetupAccuracy()
    Dim s As Worksheet, b As shape
    On Error Resume Next: Set s = WS("精度確認"): On Error GoTo 0
    If s Is Nothing Then
        Set s = ThisWorkbook.Worksheets.Add(After:=WS("内点結果"))
        s.name = "精度確認"
    End If
    With s
        .Columns("A").ColumnWidth = 3: .Columns("B").ColumnWidth = 24
        .Columns("C").ColumnWidth = 18: .Columns("D:E").ColumnWidth = 21: .Columns("F").ColumnWidth = 48
        .Range("B2:F14").Font.name = "Yu Gothic": .Range("B2:F14").Font.Size = 10
        .rows("2:14").RowHeight = 23
        .Range("B2:F2").Merge: .Range("B2").Value2 = "解析精度の確認   /   同じ評価点での感度比較"
        .Range("B2:F2").Font.Bold = True: .Range("B2:F2").Font.Size = 14
        .Range("B2:F2").Font.color = vbWhite: .Range("B2:F2").interior.color = RGB(30, 61, 88)
        .Range("B4:F4").Value2 = Array("確認項目", "判定", "最大比・変位差 [m]", "最大応力差 [kPa]", "比較条件")
        .Range("B4:F4").interior.color = RGB(214, 232, 240): .Range("B4:F4").Font.Bold = True
        .Range("B5:B9").Value2 = Application.Transpose(Array("線形残差・内点積分", "合力の不釣合い", "モーメントの不釣合い", "FMM次数の感度", "メッシュの感度"))
        .Range("F5:F9").ShrinkToFit = True
        .Range("D5:E9").NumberFormat = "0.000E+00"
        .Range("B5:F9").Borders(xlInsideHorizontal).color = RGB(209, 222, 229)
        .Range("B11:F11").Merge: .Range("B12:F12").Merge: .Range("B13:F13").Merge
        .Range("B11").Value2 = "判定は領域別の釣合い比 1E-4、各内点の変位・応力の差は絶対許容差＋比較値の0.1%。"
        .Range("B12").Value2 = "比較は最大2回の追加解析を行います。次数上限・評価点なし・計算予算超過は未確認として残します。"
        .Range("B13").Value2 = "2水準の変化量は誤差の上限ではありません。境界や角部のピーク応力は別途確認してください。"
        .Range("B11:F13").Font.color = RGB(62, 83, 99)
        On Error Resume Next: .shapes("CompareAccuracy").Delete: On Error GoTo 0
        Set b = .shapes.AddShape(5, .Range("B15").left, .Range("B15").Top, 218, 31)
        b.name = "CompareAccuracy": b.TextFrame.Characters.text = "FMM・メッシュの精度を比較"
        b.Fill.ForeColor.RGB = RGB(8, 105, 113): b.line.Visible = False
        b.OnAction = "BEM_CompareAccuracy"
        .PageSetup.PrintArea = "$B$2:$F$17"
    End With
    ClearAccuracy
End Sub

Public Sub ClearAccuracy()
    Dim s As Worksheet
    AccuracyJSON = ""
    On Error Resume Next: Set s = WS("精度確認"): On Error GoTo 0
    If s Is Nothing Then Exit Sub
    s.Range("C5:F9").ClearContents: s.Range("C5:C9").interior.color = RGB(238, 242, 245)
    s.Range("C5:C9").Value2 = "未確認"
End Sub

Private Sub Verdict(ByVal n As Long, ByVal passed As Boolean, ByVal detail As String)
    With WS("精度確認")
        .Cells(n, 3).Value2 = IIf(passed, "基準内", "要確認")
        .Cells(n, 3).interior.color = IIf(passed, RGB(207, 240, 224), RGB(255, 225, 187))
        .Cells(n, 6).Value2 = detail
    End With
End Sub

Public Sub ReportBalance()
    Dim name As Variant, sr As CSolveRegion, f As Double, m As Double, s As Worksheet
    ClearAccuracy
    For Each name In SolveData.keys
        Set sr = SolveData(name)
        MeasureEquilibrium sr
        f = MaxDouble(f, sr.ForceRatio): m = MaxDouble(m, sr.MomentRatio)
    Next name
    Set s = WS("精度確認")
    s.Range("D5").Value2 = SolveResidual: s.Range("D6").Value2 = f: s.Range("D7").Value2 = m
    Verdict 5, SolveAllChecks, "真の相対残差を表示"
    Verdict 6, f <= BAL_TOL, "領域別の最大値 / 積分した表面力の大きさ"
    Verdict 7, m <= BAL_TOL, "各領域の局所原点まわり / 代表長で正規化"
    If SolveBackend = "dense" Then s.Range("C8").Value2 = "対象外"
    AccuracyJSON = "{""force_ratio_max"":" & JNum(f) & ",""moment_ratio_max"":" & JNum(m) & ",""balance_tolerance"":" & JNum(BAL_TOL) & ",""balance_passed"":" & LCase$(CStr(f <= BAL_TOL And m <= BAL_TOL)) & "}"
End Sub

Private Function CompareTrial(ByVal meshFactor As Long, ByVal trialOrder As Long, ByVal dest As Long, ByVal detail As String) As String
    Dim original As Object, oldModels As Object, oldPairs As Collection, oldReports As Object, oldStats As Variant
    Dim rows As New Collection, ok As Boolean, entry As Variant, i As Long, j As Long, name As Variant
    Dim a As Double, b As Double, diff As Double, du As Double, ds As Double, target As Double
    Dim s As Worksheet, retained As Double, message As String, number As Long, trialDOF As Long
    Set s = WS("精度確認")
    Set original = SolveData: Set oldModels = Models: Set oldPairs = InterfacePairs: Set oldReports = FieldReports
    oldStats = Array(SolveDOF, SolveResidual, SolveConverged, SolveBackend, SolveIterations, SolveCycles, SolveLinearInfo, InterfaceJump, InterfaceImbalance, FmmOrder, MeshFingerprint, RequestedBackend)
    On Error GoTo Failed
    For Each name In original.keys: retained = retained + original(name).EstimatedMB: Next name
    If meshFactor > 1 Then BuildModels meshFactor
    SolveBoundary trialOrder, original, retained
    trialDOF = SolveDOF: ok = SolveConverged
    If Not ok Then Fail "比較側の線形残差が未達です。"
    EvaluateAllFields rows, ok
    If Not ok Then Fail "比較側の内点積分が未達です。"
    If rows.Count <> UBound(SolvedInterior, 1) Then Fail "評価点数が一致しません。"
    For i = 1 To rows.Count
        entry = rows(i)
        If entry(0) <> SolvedInterior(i, 1) Or entry(1) <> SolvedInterior(i, 2) Then Fail "評価点IDが一致しません。"
        For j = 6 To 14
            If j <> 8 Or CurrentDimension() = 3 Then
                a = SolvedInterior(i, j): b = entry(j - 1): diff = Abs(a - b)
                If j <= 8 Then
                    du = MaxDouble(du, diff): target = DisplacementTolerance
                Else
                    ds = MaxDouble(ds, diff): target = StressTolerance
                End If
                If diff > target + tol * MaxDouble(Abs(a), Abs(b)) Then ok = False
            End If
        Next j
    Next i
    GoTo Restore
Failed:
    number = Err.number: message = Err.description
Restore:
    On Error GoTo 0
    ReleaseWorkspace
    Set SolveData = original: Set Models = oldModels: Set InterfacePairs = oldPairs: Set FieldReports = oldReports
    SolveDOF = oldStats(0): SolveResidual = oldStats(1): SolveConverged = oldStats(2): SolveBackend = oldStats(3)
    SolveIterations = oldStats(4): SolveCycles = oldStats(5): SolveLinearInfo = oldStats(6)
    InterfaceJump = oldStats(7): InterfaceImbalance = oldStats(8): FmmOrder = oldStats(9)
    MeshFingerprint = oldStats(10): RequestedBackend = oldStats(11)
    If number = 18 Then Err.Raise 18
    If number <> 0 Then
        s.Cells(dest, 6).Value2 = message
        CompareTrial = "{""status"":""unresolved"",""reason"":" & JQuote(message) & "}"
        Exit Function
    End If
    s.Cells(dest, 4).Value2 = du: s.Cells(dest, 5).Value2 = ds
    Verdict dest, ok, detail & "  /  " & trialDOF & " 自由度"
    CompareTrial = "{""status"":" & JQuote(IIf(ok, "within_tolerance", "review")) & ",""p"":" & trialOrder & ",""mesh_factor"":" & meshFactor & ",""dof"":" & trialDOF & ",""max_du_m"":" & JNum(du) & ",""max_ds_kPa"":" & JNum(ds) & "}"
End Function

Public Function API_CompareAccuracy() As String
    Dim originalEvents As Boolean, originalScreen As Boolean, originalStatus As Variant, originalCancel As Long
    Dim p As Long, pMax As Long, fmm As String, mesh As String, msg As String, status As String
    If Busy Then API_CompareAccuracy = "ERROR: 処理中です。": Exit Function
    originalEvents = Application.EnableEvents: originalScreen = Application.ScreenUpdating
    originalStatus = Application.StatusBar: originalCancel = Application.EnableCancelKey
    On Error GoTo Failed
    If LastSolvedFingerprint <> InputFingerprint() Or SolveData Is Nothing Then
        status = SolveCore()
    End If
    Busy = True: Application.EnableEvents = False: Application.ScreenUpdating = False: Application.EnableCancelKey = xlErrorHandler
    ReportBalance
    If Not SolveAllChecks Then Fail "元の解析が精度未達です。"
    If IsEmpty(SolvedInterior) Then Fail "比較する評価点がありません。"
    p = FmmOrder: pMax = IIf(CurrentDimension() = 2, 8, 6)
    If SolveBackend = "dense" Then
        fmm = "{""status"":""not_applicable""}"
    ElseIf p >= pMax Then
        WS("精度確認").Range("F8").Value2 = "次数上限のため未確認"
        fmm = "{""status"":""order_limit""}"
    Else
        fmm = CompareTrial(1, MinLong(pMax, p + 2), 8, "p = " & p & " → " & MinLong(pMax, p + 2))
    End If
    If InputFingerprint() <> LastSolvedFingerprint Then Fail "比較中に入力が変更されました。"
    mesh = CompareTrial(2, p, 9, "各方向の分割数を2倍")
    If InputFingerprint() <> LastSolvedFingerprint Then Fail "比較中に入力が変更されました。"
    AccuracyJSON = left$(AccuracyJSON, Len(AccuracyJSON) - 1) & ",""relative_tolerance"":" & JNum(tol) & ",""fmm"":" & fmm & ",""mesh"":" & mesh & "}"
    API_CompareAccuracy = AccuracyJSON
    GoTo Finished
Failed:
    msg = Err.description
    If Err.number = 18 Then msg = "比較を中断しました。"
    API_CompareAccuracy = "ERROR: " & msg
    On Error Resume Next
    If LastSolvedFingerprint <> InputFingerprint() Then MarkChanged
Finished:
    Application.EnableCancelKey = originalCancel: Application.StatusBar = originalStatus
    Application.EnableEvents = originalEvents: Application.ScreenUpdating = originalScreen: Busy = False
End Function

Public Sub BEM_CompareAccuracy()
    Dim answer As String
    answer = API_CompareAccuracy()
    If left$(answer, 6) = "ERROR:" Then MsgBox answer, vbExclamation, "精度確認"
    WS("精度確認").Activate
End Sub

'Read only the numeric and enumerated fields written by SaveSolvedResults.
'Never evaluate imported text as a worksheet expression.
Private Function AuditValue(ByVal payload As String, ByVal field As String, ByVal pattern As String, Optional ByVal required As Boolean = True) As String
    Dim re As Object, hits As Object
    Set re = CreateObject("VBScript.RegExp")
    re.pattern = """" & field & """\s*:\s*(" & pattern & ")\s*[,}]"
    re.Global = True
    Set hits = re.Execute(payload)
    If hits.Count > 1 Or (required And hits.Count = 0) Then Fail "report.json の判定項目が不正です。 " & field
    If hits.Count = 1 Then AuditValue = hits(0).SubMatches(0)
End Function

Private Function AuditBlock(ByVal payload As String, ByVal field As String) As String
    Dim re As Object, hits As Object
    Set re = CreateObject("VBScript.RegExp")
    re.pattern = """" & field & """\s*:\s*\{"
    Set hits = re.Execute(payload)
    If hits.Count = 0 Then Exit Function
    Dim i As Long, pos As Long, depth As Long, ch As String, quoted As Boolean
    pos = hits(0).FirstIndex + hits(0).Length
    For i = pos To Len(payload)
        ch = mid$(payload, i, 1)
        If quoted Then
            If ch = "\" Then
                i = i + 1
            ElseIf ch = """" Then
                quoted = False
            End If
        ElseIf ch = """" Then
            quoted = True
        ElseIf ch = "{" Then
            depth = depth + 1
        ElseIf ch = "}" Then
            depth = depth - 1
            If depth = 0 Then AuditBlock = mid$(payload, pos, i - pos + 1): Exit Function
        End If
    Next i
    Fail "report.json の判定が途中で切れています。 " & field
End Function

Private Function AuditNumber(ByVal payload As String, ByVal field As String) As Double
    AuditNumber = Val(AuditValue(payload, field, "[0-9]+(\.[0-9]+)?([Ee][+-]?[0-9]+)?"))
End Function

Public Function AccuracyStatus(ByVal payload As String, ByVal solved As Boolean) As String
    Dim compact As String
    compact = Replace(Replace(Replace(Replace(payload, " ", ""), vbTab, ""), vbLf, ""), vbCr, "")
    If Not solved Then
        AccuracyStatus = "solver_unmet"
    ElseIf InStr(compact, """status"":""review""") > 0 Or InStr(compact, """balance_passed"":false") > 0 Then
        AccuracyStatus = "review"
    ElseIf InStr(compact, """mesh"":{") = 0 Or InStr(compact, """fmm"":{") = 0 Or InStr(compact, """status"":""unresolved""") Or InStr(compact, """status"":""order_limit""") Then
        AccuracyStatus = "incomplete"
    Else
        AccuracyStatus = "within_tolerance"
    End If
End Function

Public Function ImportedAudit(ByVal report As String, ByRef passed As Boolean) As Variant
    Dim data(1 To 5, 1 To 4) As Variant, info As String, raw As String, flag As String, part As String
    Dim j As Long, field As Variant, tol As Double, status As String, line As String
    flag = AuditValue(report, "all_requested_checks_passed", "true|false")
    raw = AuditValue(report, "solver_checks_passed", "true|false", False)
    If raw <> "" Then flag = raw
    passed = (flag = "true")
    For j = 1 To 5: data(j, 1) = "未確認": Next j
    data(1, 1) = IIf(passed, "基準内", "要確認"): data(1, 4) = "取込元の残差・内点積分判定"
    line = AuditBlock(report, "linear_solver")
    If InStr(line, """true_relative_residual""") > 0 Then data(1, 2) = AuditNumber(line, "true_relative_residual")
    info = AuditBlock(report, "accuracy_checks")
    If info <> "" Then
        tol = AuditNumber(info, "balance_tolerance")
        If tol <= 0# Then Fail "釣合いの許容差が不正です。"
        data(2, 2) = AuditNumber(info, "force_ratio_max"): data(3, 2) = AuditNumber(info, "moment_ratio_max")
        For j = 2 To 3
            data(j, 1) = IIf(data(j, 2) <= tol, "基準内", "要確認")
            data(j, 4) = "取込元の釣合い許容差 " & JNum(tol)
        Next j
        If (AuditValue(info, "balance_passed", "true|false") = "true") <> (data(2, 2) <= tol And data(3, 2) <= tol) Then Fail "釣合い比と判定が一致しません。"
        For j = 4 To 5
            field = IIf(j = 4, "fmm", "mesh")
            part = AuditBlock(info, CStr(field))
            If part <> "" Then
                status = Replace(AuditValue(part, "status", """[a-z_]+"""), """", "")
                Select Case status
                Case "review", "within_tolerance"
                    data(j, 1) = IIf(status = "review", "要確認", "基準内")
                    data(j, 2) = AuditNumber(part, "max_du_m"): data(j, 3) = AuditNumber(part, "max_ds_kPa")
                    data(j, 4) = "取込値  p = " & AuditNumber(part, "p") & "  /  " & AuditNumber(part, "dof") & " 自由度"
                Case "not_applicable"
                    If j <> 4 Then Fail "メッシュの感度判定が不正です。"
                    data(j, 1) = "対象外"
                Case "unresolved", "order_limit"
                    data(j, 4) = IIf(status = "order_limit", "次数上限", "比較未達。元の report.json を確認")
                Case Else
                    Fail "未知の精度判定です。"
                End Select
            End If
        Next j
    End If
    ImportedAudit = data
End Function

Public Sub DisplayImportedAudit(ByVal data As Variant)
    Dim s As Worksheet, j As Long, needsReview As Boolean
    ClearAccuracy
    Set s = WS("精度確認")
    s.Range("C5:F9").Value2 = data
    For j = 1 To 5
        If data(j, 1) = "基準内" Or data(j, 1) = "要確認" Then
            Verdict j + 4, data(j, 1) = "基準内", CStr(data(j, 4))
            If data(j, 1) = "要確認" And j > 1 Then needsReview = True
        End If
    Next j
    If needsReview Then WS("操作").Range("B22").Value2 = "取込済み（精度に要確認あり）"
End Sub

