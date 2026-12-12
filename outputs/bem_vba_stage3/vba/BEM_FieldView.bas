Attribute VB_Name = "BEM_FieldView"
Option Explicit

Private Sub ViewInput(ByVal box As Range, ByVal value As String, Optional ByVal choices As String = "")
    PanelText box, value, RGB(255, 243, 203), RGB(13, 70, 144), True, True
    box.Validation.Delete
    If Len(choices) > 0 Then box.Validation.Add xlValidateList, xlValidAlertStop, xlBetween, choices
End Sub

Public Sub SetupFieldView(ByVal s As Worksheet)
    Dim navy As Long, pale As Long, ink As Long, teal As Long
    navy = RGB(25, 55, 80): pale = RGB(236, 243, 247): ink = RGB(30, 61, 84): teal = RGB(0, 107, 108)
    With s
        .Activate: ActiveWindow.DisplayGridlines = False: ActiveWindow.Zoom = 80
        .Range("A1:AN32").UnMerge: .Range("A1:AN32").Clear
        .Columns("A:AN").ColumnWidth = 3.3: .Columns("A").ColumnWidth = 2
        .rows("1:32").RowHeight = 20: .rows(2).RowHeight = 29: .rows(4).RowHeight = 29
        .rows("8:25").RowHeight = .Range("B8").width
        .Range("A1:AN32").interior.color = vbWhite
        PanelText .Range("B2:AM2"), "応力分布と変形    /    XY 面", navy, vbWhite, True
        .Range("B2:AM2").Font.Size = 14
        PanelText .Range("B3:AM3"), "黄色の欄を選んで更新します。領域は ID を入力し、自動なら先頭を表示します。下部の表示設定は空欄で自動調整します。", pale, ink
        PanelText .Range("B4:E4"), "領域 ID", pale, ink, True, True
        ViewInput .Range("F4:K4"), "自動"
        PanelText .Range("L4:O4"), "表示量", pale, ink, True, True
        ViewInput .Range("P4:U4"), "σxx", "σxx,σyy,τxy,σ1,σ2,面内変位量,von Mises,最大せん断"
        PanelText .Range("V4:Y4"), "分割数", pale, ink, True, True
        ViewInput .Range("Z4:AC4"), "9", "6,9,18"
        PanelButton .Range("AD4:AM4"), "BEM_PlotFields", "分布図を更新", teal
        PanelText .Range("B5:AM5"), "", pale, ink, True
        PanelText .Range("B7:S7"), "応力分布・面内最大主応力の方向", navy, vbWhite, True
        PanelText .Range("V7:AM7"), "変形・変位ベクトル", navy, vbWhite, True
        PanelText .Range("B27:J27"), "", pale, ink, False, True
        PanelText .Range("K27:S27"), "", pale, ink, False, True
        PanelText .Range("V26:AM26"), "", pale, ink
        PanelText .Range("V27:AM27"), "矢印は変位の XY 成分。上下が Y、左右が X。", pale, ink
        PanelText .Range("B28:AM28"), "各マスの中心で内点積分。白は領域外、灰色は積分未達。短線は面内の最大主応力方向で、等方に近い点では省略します。", pale, ink
        PanelText .Range("B29:AM29"), "", pale, ink
        .Hyperlinks.Add Anchor:=.Range("K1:U1").Cells(1, 1), address:="", SubAddress:="'分布図'!AO7", TextToDisplay:="計算値の表を見る →"
        .Range("K1:U1").Merge
        .Columns("AO:BC").ColumnWidth = 16
        PanelText .Range("B30:AM30"), "表示設定    /    凡例の下限・上限は対で指定。範囲を超える値は端の色で表示します。3D の Z は空欄で中央。", navy, vbWhite, True
        PanelText .Range("B31:E31"), "凡例下限", pale, ink, True, True
        ViewInput .Range("F31:J31"), ""
        PanelText .Range("K31:N31"), "凡例上限", pale, ink, True, True
        ViewInput .Range("O31:S31"), ""
        PanelText .Range("T31:W31"), "変位倍率", pale, ink, True, True
        ViewInput .Range("X31:AB31"), ""
        PanelText .Range("AC31:AG31"), "断面 Z [m]", pale, ink, True, True
        ViewInput .Range("AH31:AM31"), ""
        .Range("BB7:BC7").Value2 = Array("von Mises [kPa]", "最大せん断 [kPa]")
        .Range("BB8:BC331").NumberFormat = "0.00000E+00"
        .Hyperlinks.Add Anchor:=.Range("AO1"), address:="", SubAddress:="'分布図'!A1", TextToDisplay:="← 図に戻る"
        .Range("AO7:BA7").Value2 = Array("X [m]", "Y [m]", "Z [m]", "ux [m]", "uy [m]", "σxx [kPa]", "σyy [kPa]", "τxy [kPa]", "σ1 [kPa]", "σ2 [kPa]", "方向 [度]", "|uxy| [m]", "積分判定")
        .Range("AO7:BC7").interior.color = navy: .Range("AO7:BC7").Font.color = vbWhite
        .Range("AO8:AZ331").NumberFormat = "0.00000E+00"
        .PageSetup.PrintArea = "$B$2:$AM$31": .PageSetup.Orientation = xlLandscape
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        ActiveWindow.ScrollColumn = 1: ActiveWindow.ScrollRow = 1: .Range("A1").Select
    End With
    InvalidateView
End Sub

Public Sub InvalidateView()
    Dim s As Worksheet, i As Long
    On Error Resume Next: Set s = WS("分布図"): On Error GoTo 0
    If s Is Nothing Then Exit Sub
    With s
        If .Range("B5").Value2 = "未表示  /  「分布図を更新」で現在の条件を描画します。" Then Exit Sub
        .Range("B5").Value2 = "未表示  /  「分布図を更新」で現在の条件を描画します。"
        .Range("B8:S26,V8:AM25").interior.color = vbWhite
        .Range("AO8:BC331").ClearContents
        .Range("B7").Value2 = "表示量・面内最大主応力の方向"
        .Range("B27").Value2 = "": .Range("K27").Value2 = "": .Range("V26").Value2 = "": .Range("B29").Value2 = ""
        For i = .shapes.count To 1 Step -1
            If left$(.shapes(i).name, 5) = "Plot_" Then .shapes(i).Delete
        Next i
    End With
End Sub

Private Function Palette(ByVal t As Double) As Long
    t = MaxDouble(0, MinDouble(1, t))
    If t < 0.5 Then
        Palette = RGB(62 + 366 * t, 143 + 194 * t, 198 + 62 * t)
    Else
        t = t - 0.5
        Palette = RGB(245 - 28 * t, 240 - 248 * t, 229 - 308 * t)
    End If
End Function

Private Sub Stroke(ByVal s As Worksheet, ByVal a As Double, ByVal b As Double, ByVal c As Double, ByVal d As Double, ByVal color As Long, Optional ByVal arrow As Boolean = False, Optional ByVal weight As Double = 1.15)
    Dim lineObj As shape
    If Abs(c - a) + Abs(d - b) < 0.01 Then Exit Sub
    Set lineObj = s.shapes.AddLine(a, b, c, d)
    lineObj.name = "Plot_" & lineObj.id: lineObj.Placement = xlFreeFloating
    With lineObj.line
        .ForeColor.RGB = color: .weight = weight
        If arrow Then .EndArrowheadStyle = msoArrowheadTriangle: .EndArrowheadLength = msoArrowheadShort: .EndArrowheadWidth = msoArrowheadNarrow
    End With
End Sub

Private Function BoundaryXY(ByVal sr As CSolveRegion, ByVal e As Long, ByVal t As Double) As Variant
    Dim p As Variant, weights(1 To 6) As Double, l As Long, k As Long, dx As Double, dy As Double
    p = sr.Ref.position(e, t): k = sr.Ref.FieldCount
    FieldShape 2, sr.Ref.ElementOrder, t, 0, weights
    For l = 1 To k
        dx = dx + weights(l) * sr.u(2 * (e * k + l) - 1): dy = dy + weights(l) * sr.u(2 * (e * k + l))
    Next l
    BoundaryXY = Array(p(0), p(1), dx, dy)
End Function
Private Sub DrawDisplacements(ByVal sr As CSolveRegion, ByVal s As Worksheet, ByRef data As Variant, ByVal cx As Double, ByVal cy As Double, ByVal span As Double, ByVal maxU As Double)
    Dim edges As New Collection, e As Long, j As Long, a As Variant, b As Variant, edge As Variant
    Dim units As Double, x0 As Double, y0 As Double, x As Double, y As Double, amp As Double, i As Long, segments As Long
    Dim outline As Boolean, hint As String, dx As Double, dy As Double
    With s.Range("V8:AM25")
        .interior.color = RGB(244, 248, 251)
        x0 = .left + .width / 2: y0 = .Top + .height / 2
        units = 0.76 * MinDouble(.width, .height) / span
    End With
    outline = (sr.Ref.dimension = 2 And sr.Ref.elements.count <= 400)
    If outline Then
        segments = IIf(sr.Ref.ElementOrder = 2, 2, 1)
        For e = 0 To sr.Ref.elements.count - 1
            a = BoundaryXY(sr, e, -1)
            maxU = MaxDouble(maxU, Sqr(a(2) ^ 2 + a(3) ^ 2))
            For j = 1 To segments
                b = BoundaryXY(sr, e, -1 + j * 2# / segments)
                maxU = MaxDouble(maxU, Sqr(b(2) ^ 2 + b(3) ^ 2))
                edges.Add Array(a, b): a = b
            Next j
        Next e
    End If
    amp = 1
    If maxU > 0 Then amp = MinDouble(1000000, span * 0.12 / maxU)
    If TextAt(s, 31, 24) <> "" Then
        amp = NumberAt(s, 31, 24)
        If amp <= 0 Or amp > 1000000 Then Fail "変位倍率は正の値で、100万倍以下にしてください。"
        If amp * maxU > span * 0.15 Then Fail "変形図が枠を超えます。変位倍率を下げるか空欄にしてください。"
    End If
    For Each edge In edges
        a = edge(0): b = edge(1)
        x = x0 + (a(0) - cx) * units: y = y0 - (a(1) - cy) * units
        dx = x0 + (b(0) - cx) * units: dy = y0 - (b(1) - cy) * units
        Stroke s, x, y, dx, dy, RGB(137, 151, 167), False, 1.6
        Stroke s, x + a(2) * amp * units, y - a(3) * amp * units, dx + b(2) * amp * units, dy - b(3) * amp * units, RGB(0, 113, 106), False, 1.6
    Next edge
    For i = 1 To UBound(data, 1)
        If data(i, 13) = "OK" Then
            x = x0 + (data(i, 1) - cx) * units: y = y0 - (data(i, 2) - cy) * units
            Stroke s, x, y, x + data(i, 4) * amp * units, y - data(i, 5) * amp * units, RGB(30, 89, 132), True
        End If
    Next i
    hint = IIf(outline, "  灰：変形前  緑：変形後", "  断面内の矢印のみ")
    s.Range("V26").Value2 = "変位倍率  " & Format$(amp, "0.00E+00") & hint
End Sub

Private Sub PlotGrid(ByVal sr As CSolveRegion, ByVal s As Worksheet, ByVal n As Long, ByVal component As String)
    Dim minX As Double, minY As Double, minZ As Double, maxX As Double, maxY As Double, maxZ As Double
    Dim span As Double, cx As Double, cy As Double, z As Double, data As Variant, point As Variant, p As Variant, entry As Variant
    Dim i As Long, j As Long, index As Long, valid As Long, Failed As Long, item As Long, block As Long
    Dim mid As Double, radius As Double, angle As Double, low As Double, high As Double, maxU As Double, t As Double, tol As Double
    Dim cell As Range, x As Double, y As Double, dx As Double, dy As Double, units As String, note As String, textZ As String
    Dim measures As Variant, fixed As Boolean
    Select Case component
    Case "σxx": item = 6
    Case "σyy": item = 7
    Case "τxy": item = 8
    Case "σ1": item = 9
    Case "σ2": item = 10
    Case "面内変位量": item = 12
    Case "von Mises": item = 14
    Case "最大せん断": item = 15
    Case Else: Fail "表示量をリストから選択してください。"
    End Select
    minX = 1E+250: minY = minX: minZ = minX: maxX = -minX: maxY = maxX: maxZ = maxX
    For Each p In sr.Ref.Vertices
        minX = MinDouble(minX, p(0)): maxX = MaxDouble(maxX, p(0))
        minY = MinDouble(minY, p(1)): maxY = MaxDouble(maxY, p(1))
        minZ = MinDouble(minZ, p(2)): maxZ = MaxDouble(maxZ, p(2))
    Next p
    span = MaxDouble(maxX - minX, maxY - minY)
    cx = (maxX + minX) / 2: cy = (maxY + minY) / 2: z = (minZ + maxZ) / 2
    If TextAt(s, 31, 34) <> "" Then
        If sr.Ref.dimension <> 3 Then Fail "2D の断面 Z は空欄にしてください。"
        z = NumberAt(s, 31, 34)
        If z <= minZ Or z >= maxZ Then Fail "断面 Z は領域の上下端の間に指定してください。"
    End If
    ReDim data(1 To n * n, 1 To 15)
    low = 1E+250: high = -low: block = 18 \ n
    For i = 0 To n - 1
        For j = 0 To n - 1
            index = index + 1
            Application.StatusBar = "断面の内点積分  " & index & " / " & n * n: DoEvents
            point = Array(cx + ((j + 0.5) / n - 0.5) * span, cy - ((i + 0.5) / n - 0.5) * span, z)
            data(index, 1) = point(0): data(index, 2) = point(1): data(index, 3) = z
            If Not StrictlyInside(sr.Ref, point) Then
                data(index, 13) = "領域外"
            ElseIf Not EvaluatePoint(sr, 0, entry, point) Then
                data(index, 13) = "積分未達": Failed = Failed + 1
            Else
                valid = valid + 1: data(index, 13) = "OK"
                data(index, 4) = entry(5): data(index, 5) = entry(6)
                data(index, 6) = entry(8): data(index, 7) = entry(9): data(index, 8) = entry(11)
                mid = (entry(8) + entry(9)) / 2
                radius = Sqr(((entry(8) - entry(9)) / 2) ^ 2 + entry(11) ^ 2)
                data(index, 9) = mid + radius: data(index, 10) = mid - radius
                If radius > MaxDouble(StressTolerance, Abs(mid) * 0.00000001) Then
                    data(index, 11) = Application.WorksheetFunction.Atan2(entry(8) - entry(9), 2 * entry(11)) * 90 / PI
                End If
                data(index, 12) = Sqr(entry(5) ^ 2 + entry(6) ^ 2): maxU = MaxDouble(maxU, data(index, 12))
                measures = StressMeasures(entry(8), entry(9), entry(10), entry(11), entry(12), entry(13))
                data(index, 14) = measures(0): data(index, 15) = measures(1)
                low = MinDouble(low, data(index, item)): high = MaxDouble(high, data(index, item))
            End If
        Next j
    Next i
    If valid = 0 Then Fail "有効な内点がありません。分割数や内点積分の設定を見直してください。"
    s.Range("AO8").Resize(n * n, 15).Value2 = data
    fixed = (TextAt(s, 31, 6) <> "" Or TextAt(s, 31, 15) <> "")
    If fixed Then
        low = NumberAt(s, 31, 6): high = NumberAt(s, 31, 15)
        If high <= low Then Fail "凡例上限は下限より大きな値を指定してください。"
    End If
    tol = IIf(item = 12, DisplacementTolerance, StressTolerance)
    If fixed Then tol = 0
    For index = 1 To n * n
        i = (index - 1) \ n: j = (index - 1) Mod n
        Set cell = s.Cells(8 + i * block, 2 + j * block).Resize(block, block)
        If data(index, 13) = "OK" Then
            t = 0.5
            If high - low > tol Then t = (data(index, item) - low) / (high - low)
            cell.interior.color = Palette(t)
            If Not IsEmpty(data(index, 11)) Then
                angle = data(index, 11) * PI / 180
                x = cell.left + cell.width / 2: y = cell.Top + cell.height / 2
                dx = cell.width * 0.31 * Cos(angle): dy = cell.height * 0.31 * Sin(angle)
                Stroke s, x - dx, y + dy, x + dx, y - dy, RGB(21, 52, 75), False, 1.4
            End If
        ElseIf data(index, 13) = "積分未達" Then
            cell.interior.color = RGB(164, 169, 176)
        End If
    Next index
    For i = 0 To 17
        s.Cells(26, i + 2).interior.color = Palette(IIf(high - low > tol, i / 17, 0.5))
    Next i
    units = IIf(item = 12, "m", "kPa")
    s.Range("B7").Value2 = component & " [" & units & "]  /  面内最大主応力の方向"
    s.Range("B27").Value2 = IIf(fixed, "下限  ", "最小  ") & Format$(low, "0.000E+00")
    s.Range("K27").Value2 = IIf(fixed, "上限  ", "最大  ") & Format$(high, "0.000E+00")
    If high - low <= tol Then note = "  /  許容差内で一様"
    If sr.Ref.dimension = 3 Then textZ = "  /  Z = " & Format$(z, "0.0000E+00") & " m"
    s.Range("B5").Value2 = sr.Ref.RegionName & textZ & "  /  " & component & " [" & units & "]  /  有効 " & valid & " 点  /  積分未達 " & Failed & " 点" & note
    s.Range("B29").Value2 = "図の範囲 [m]    X  " & Format$(cx - span / 2, "0.0000E+00") & " ～ " & Format$(cx + span / 2, "0.0000E+00") & "       Y  " & Format$(cy - span / 2, "0.0000E+00") & " ～ " & Format$(cy + span / 2, "0.0000E+00")
    DrawDisplacements sr, s, data, cx, cy, span, maxU
End Sub

Private Function DisplayOptions(ByVal s As Worksheet) As String
    DisplayOptions = Join(Array(TextAt(s, 31, 6), TextAt(s, 31, 15), TextAt(s, 31, 24), TextAt(s, 31, 34)), "|")
End Function

Public Function API_PlotFields() As String
    Dim options As String
    Dim oldEvents As Boolean, oldScreen As Boolean, oldStatus As Variant, oldCancel As Long, status As String
    Dim n As Double, region As String, key As Variant, s As Worksheet, selected As String, component As String, msg As String
    If Busy Then API_PlotFields = "ERROR: 処理中です。": Exit Function
    oldEvents = Application.EnableEvents: oldScreen = Application.ScreenUpdating
    oldStatus = Application.StatusBar: oldCancel = Application.EnableCancelKey
    On Error GoTo Failed
    Set s = WS("分布図")
    InvalidateView
    options = DisplayOptions(s)
    n = NumberAt(s, 4, 26)
    If n <> 6 And n <> 9 And n <> 18 Then Fail "分割数は6、9、18のいずれかです。"
    selected = Trim$(CStr(s.Range("F4").Value2)): component = CStr(s.Range("P4").Value2)
    If SolveData Is Nothing Or LastSolvedFingerprint <> InputFingerprint() Then status = SolveCore()
    If Not SolveConverged Then Fail "線形残差の基準を満たしていないため描画できません。"
    region = selected
    If selected = "自動" Or selected = "" Then
        For Each key In SolveData.keys: region = CStr(key): Exit For: Next key
    End If
    If Not SolveData.Exists(region) Then Fail "指定した領域 ID はありません。"
    Busy = True: Application.EnableEvents = False: Application.ScreenUpdating = False: Application.EnableCancelKey = xlErrorHandler
    s.Range("B5").Value2 = "計算中"
    PlotGrid SolveData(region), s, CLng(n), component
    If InputFingerprint() <> LastSolvedFingerprint Then MarkChanged: Fail "入力が変わりました。再計算してください。"
    If options <> DisplayOptions(s) Or selected <> Trim$(CStr(s.Range("F4").Value2)) Or n <> NumberAt(s, 4, 26) Or component <> s.Range("P4").Value2 Then Fail "表示設定が変わりました。更新してください。"
    API_PlotFields = "OK: " & s.Range("B5").Value2
    GoTo Finished
Failed:
    msg = Err.description
    If Err.number = 18 Then msg = "分布図の更新を中断しました。"
    API_PlotFields = "ERROR: " & msg
    On Error Resume Next
    InvalidateView
    s.Range("B5").Value2 = API_PlotFields
Finished:
    Application.EnableEvents = oldEvents: Application.ScreenUpdating = oldScreen
    Application.StatusBar = oldStatus: Application.EnableCancelKey = oldCancel: Busy = False
End Function

Public Sub BEM_PlotFields()
    Dim status As String: status = API_PlotFields()
    WS("分布図").Activate: ActiveWindow.ScrollColumn = 1: ActiveWindow.ScrollRow = 1
    If left$(status, 6) = "ERROR:" Then MsgBox status, vbExclamation, "分布図"
End Sub

