Attribute VB_Name = "BEM_MeshEditor"
Option Explicit

Private selectedRegion As String, selectedEdge As String, selectedKey As String
Private previewKey As String
Private azimuth As Double, elevation As Double

Public Sub SetupMeshEditor()
    Dim s As Worksheet, navy As Long, teal As Long, ink As Long, pale As Long, i As Long, b As shape
    navy = RGB(25, 55, 80): teal = RGB(0, 107, 108): pale = RGB(236, 243, 247): ink = RGB(30, 61, 84)
    Set s = WS("メッシュ表示")
    With s
        .Activate: ActiveWindow.Zoom = 80: ActiveWindow.DisplayGridlines = False
        For Each b In .shapes
            If left$(b.name, 3) = "Go_" Then b.Delete
        Next b
        .Range("A1:S30").UnMerge: .Range("A1:S30").Clear
        .columns("A:M").ColumnWidth = 9.8: .columns("N").ColumnWidth = 2
        .columns("O:S").ColumnWidth = 12
        .rows("1:30").RowHeight = 20: .rows(2).RowHeight = 27
        .rows(13).RowHeight = 29: .rows(18).RowHeight = 28
        .Range("A1:S30").Font.name = "Yu Gothic": .Range("A1:S30").Font.Size = 10
        .Range("A1:S30").interior.color = vbWhite
        PanelText .Range("A1:C1"), "← ホームに戻る", pale, ink, True
        .Hyperlinks.Add .Range("A1"), "", "'ホーム'!A1", , "← ホームに戻る"
        PanelText .Range("D1:H1"), "境界条件の表を開く", pale, ink, True
        .Hyperlinks.Add .Range("D1"), "", "'境界条件'!A5", , "境界条件の表を開く"
        PanelText .Range("I1:M1"), "断面の結果を比較する", pale, ink, True
        .Hyperlinks.Add .Range("I1"), "", "'断面比較'!A1", , "断面の結果を比較する"
        PanelText .Range("A2:M2"), "モデルと境界条件    /    図の番号または 2D の線をクリック", navy, vbWhite, True
        .Range("A2").Font.Size = 13
        PanelText .Range("A3:M3"), "メッシュ生成で図を更新します。", pale, ink
        PanelText .Range("A4:M4"), "青緑の三角は拘束、橙の矢印は表面力、水色の破線は参考水位です。記号は代表点に表示します。", pale, ink
        PanelText .Range("A5:M5"), "", pale, ink
        PanelText .Range("O2:S2"), "01   境界を選んで編集", navy, vbWhite, True
        PanelText .Range("O3:S3"), "変更は下の「条件を反映」で確定します。", pale, ink
        PanelText .Range("O4:P4"), "領域", pale, ink, True
        PanelText .Range("Q4:S4"), "", pale, ink
        PanelText .Range("O5:P5"), "境界", pale, ink, True
        PanelText .Range("Q5:S5"), "", pale, ink
        PanelText .Range("O6:S6"), "図の番号または下の一覧から選択", teal, vbWhite, True
        .Range("O7:S7").Value2 = Array("成分", "種別", "始値", "終値", "")
        .Range("R7:S7").Merge: .Range("O7:S7").Font.Bold = True
        .Range("O7:S7").interior.color = pale: .Range("O7:S11").HorizontalAlignment = xlCenter
        For i = 8 To 10
            .Cells(i, 15).Value2 = mid$("XYZ", i - 7, 1)
            .Range("R" & i & ":S" & i).Merge
        Next i
        PanelText .Range("O11:P11"), "分布軸", pale, ink, True
        PanelText .Range("Q11:S11"), "", RGB(255, 245, 208), ink, False, True
        .Range("P8:S10").interior.color = RGB(255, 245, 208)
        .Range("P8:S10,Q11:S11").Font.color = RGB(28, 87, 145)
        With .Range("P8").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "u,t,p"
        End With
        With .Range("P9:P10").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "u,t"
        End With
        With .Range("Q11").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "X,Y,Z"
        End With
        PanelButton .Range("O12:S12"), "BEM_ApplySelection", "条件を反映してメッシュを更新", teal
        PanelText .Range("O13:S13"), "u 変位 [m]   t 表面力 [kPa]   p 内向き圧力 [kPa]", pale, ink
        .Range("O13").WrapText = True
        PanelText .Range("O14:S14"), "02   表示設定    /    解析条件には影響しません", navy, vbWhite, True
        PanelText .Range("O15:P15"), "方位角 [度]", pale, ink
        .Range("Q15").Value2 = 45: .Range("R15").Value2 = "仰角 [度]": .Range("S15").Value2 = 35.26438968
        .Range("S15").NumberFormat = "0.0"
        PanelText .Range("O16:Q16"), "2D 参考水位 Y [m]", pale, ink
        .Range("R16:S16").Merge
        .Range("Q15,S15,R16:S16").interior.color = RGB(255, 245, 208)
        PanelButton .Range("O17:S17"), "BEM_UpdateView", "表示を更新", RGB(39, 91, 124)
        PanelText .Range("O18:S18"), "3D は方位角と仰角を指定。参考水位は図示だけで、水圧荷重は別に設定します。", pale, ink
        .Range("O18").WrapText = True
        PanelText .Range("O19:S19"), "03   境界一覧    /    行をダブルクリック", navy, vbWhite, True
        .Range("O20:S20").Value2 = Array("番号", "領域", "境界", "材料", "条件")
        .Range("O20:S20").interior.color = pale: .Range("O20:S20").Font.Bold = True
        .Range("O20:S20").HorizontalAlignment = xlCenter
        .Range("A1:S30").VerticalAlignment = xlCenter
        .PageSetup.PrintArea = "$A$1:$S$30": .PageSetup.Orientation = xlLandscape
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        .Range("A1").Select
    End With
End Sub

Public Sub ForgetSelection()
    selectedKey = "": previewKey = ""
    With WS("メッシュ表示")
        .Range("Q4:S5,P8:S10,Q11:S11").ClearContents
        .Range("O13").Value2 = "u 変位 [m]   t 表面力 [kPa]   p 内向き圧力 [kPa]"
        .Range("O6").Value2 = "表示を更新して境界を選択"
    End With
End Sub

Public Sub RememberMeshView()
    Dim s As Worksheet
    Set s = WS("メッシュ表示")
    If s.ChartObjects.count = 0 Then Exit Sub
    If left$(CStr(s.Range("A3").Value2), 4) = "生成済み" Then previewKey = InputFingerprint()
End Sub

Public Sub StartMeshView(ByVal s As Worksheet)
    ForgetSelection
    ClearMeshButtons s
    s.Range("A3").Value2 = "表示設定を確認し、図を更新してください。"
    If CurrentDimension() = 3 Then
        azimuth = NumberAt(s, 15, 17): elevation = NumberAt(s, 15, 19)
        If Abs(azimuth) > 360 Or Abs(elevation) > 90 Then Fail "方位角は±360度、仰角は±90度の範囲で指定します。"
        azimuth = azimuth * PI / 180: elevation = elevation * PI / 180
    ElseIf TextAt(s, 16, 18) <> "" Then
        Call NumberAt(s, 16, 18)
    End If
    s.Range("O21:S" & MaxLong(30, s.Cells(s.rows.count, 15).End(xlUp).row)).Clear
End Sub

Public Function MeshProjection(ByVal p As Variant) As Variant
    MeshProjection = Array(Cos(azimuth) * p(0) - Sin(azimuth) * p(1), _
        Cos(elevation) * p(2) - Sin(elevation) * (Sin(azimuth) * p(0) + Cos(azimuth) * p(1)))
End Function

Private Function GroupRow(ByVal id As String, ByVal edge As String, ByVal fallback As Boolean) As Long
    Dim s As Worksheet, i As Long, group As String
    Set s = WS("境界条件")
    For i = FIRST_ROW To LastRow(s, 12)
        If TextAt(s, i, 1) = id Then
            group = UCase$(TextAt(s, i, 2))
            If group = edge Then GroupRow = i: Exit Function
            If group = "ALL" And fallback Then GroupRow = i
        End If
    Next i
End Function

Public Function API_SelectBoundary(ByVal seriesId As Long) As String
    Dim items As Variant, s As Worksheet
    On Error GoTo Failed
    Set s = WS("メッシュ表示")
    items = Split(s.ChartObjects("BEMMesh").chart.SeriesCollection(seriesId).name, "/")
    If UBound(items) <> 1 Then Fail "一覧の境界名を選んでください。"
    API_SelectBoundary = SelectMeshGroup(CStr(items(0)), CStr(items(1)))
    Exit Function
Failed:
    API_SelectBoundary = "ERROR: " & Err.description
End Function

Public Function SelectMeshGroup(ByVal id As String, ByVal edge As String) As String
    Dim s As Worksheet, bc As Worksheet, r As CBemRegion, i As Long, j As Long, msg As String
    On Error GoTo Failed
    If Busy Then Fail "処理中です。"
    selectedKey = ""
    Set s = WS("メッシュ表示"): Set bc = WS("境界条件")
    If previewKey = "" Or previewKey <> InputFingerprint() Then Fail "入力が変わりました。表示を更新してください。"
    EnsureMesh
    If Not Models.Exists(id) Then Fail "領域を選び直してください。"
    Set r = Models(id)
    If Not r.groups.Exists(edge) Then Fail "節点の間の線、または一覧の行を選んでください。"
    If r.InterfaceGroups.Exists(edge) Then Fail "接合境界です。「接合」シートで編集します。"
    i = GroupRow(id, edge, True)
    If i = 0 Then Fail "境界条件が見つかりません。"
    msg = "選択中    " & id & "  /  " & edge
    If UCase$(TextAt(bc, i, 2)) = "ALL" Then
        If TextAt(bc, i, 9) <> "" Then Fail "ALL の線形分布は「境界条件」で編集してください。"
        msg = msg & "    (ALL から個別指定へ)"
    End If
    With s
        .Range("Q4").Value2 = id: .Range("Q5").Value2 = edge
        .Range("P8:S10").ClearContents
        For j = 0 To r.dimension - 1
            .Cells(8 + j, 16).Value2 = bc.Cells(i, 3 + 2 * j).Value2
            .Cells(8 + j, 17).Value2 = bc.Cells(i, 4 + 2 * j).Value2
            .Cells(8 + j, 18).Value2 = bc.Cells(i, 10 + j).Value2
        Next j
        .Range("Q11").Value2 = bc.Cells(i, 9).Value2
        .Range("P10:S10").interior.color = IIf(r.dimension = 2, RGB(231, 236, 240), RGB(255, 245, 208))
        .Range("O6").Value2 = msg
        .Range("O13").Value2 = "u 変位 [m]   t 表面力 [kPa]   p 内向き圧力 [kPa]"
    End With
    selectedRegion = id: selectedEdge = edge: selectedKey = previewKey
    SelectMeshGroup = "OK: " & msg
    Exit Function
Failed:
    SelectMeshGroup = "ERROR: " & Err.description
End Function

Public Function API_ApplySelection() As String
    Dim s As Worksheet, bc As Worksheet, i As Long, j As Long, oldEvents As Boolean, msg As String
    Dim data(1 To 1, 1 To 12) As Variant, saved As Variant, target As Range, pending As Boolean, cell As Range
    If Busy Then API_ApplySelection = "ERROR: 処理中です。": Exit Function
    oldEvents = Application.EnableEvents
    On Error GoTo Failed
    Set s = WS("メッシュ表示"): Set bc = WS("境界条件")
    If selectedKey = "" Or selectedKey <> InputFingerprint() Then Fail "表示を更新し、境界を選び直してください。"
    If selectedRegion <> TextAt(s, 4, 17) Or selectedEdge <> TextAt(s, 5, 17) Then Fail "境界を選び直してください。"
    i = GroupRow(selectedRegion, selectedEdge, False)
    If i = 0 Then i = LastRow(bc, 12) + 1
    If i > 10005 Then Fail "境界条件の行数上限に達しました。"
    Set target = bc.Cells(i, 1).Resize(1, 12)
    For Each cell In target
        If cell.HasFormula Then Fail "数式を含む行です。「境界条件」で直接編集してください。"
    Next cell
    saved = target.Value2
    data(1, 1) = selectedRegion: data(1, 2) = selectedEdge
    For j = 0 To CurrentDimension() - 1
        data(1, 3 + j * 2) = LCase$(TextAt(s, 8 + j, 16))
        If j > 0 And data(1, 3) = "p" And data(1, 3 + j * 2) = "" Then data(1, 3 + j * 2) = "t"
        If Len(data(1, 3 + j * 2)) <> 1 Or InStr("utp", data(1, 3 + j * 2)) = 0 Then Fail "種別を u、t、p から選んでください。"
        If j > 0 And data(1, 3) = "p" Then
            data(1, 4 + j * 2) = ZeroIfBlank(s, 8 + j, 17)
        Else
            data(1, 4 + j * 2) = NumberAt(s, 8 + j, 17)
        End If
        If TextAt(s, 8 + j, 18) <> "" Then data(1, 10 + j) = NumberAt(s, 8 + j, 18)
    Next j
    data(1, 9) = UCase$(TextAt(s, 11, 17))
    If Len(data(1, 9)) > 1 Then Fail "分布軸を X、Y、Z から選んでください。"
    Application.EnableEvents = False: pending = True
    target.Value2 = data
    MarkChanged True
    msg = GenerateCore(True)
    pending = False
    API_ApplySelection = "OK: " & selectedRegion & "/" & selectedEdge & " に反映しました。再解析してください。"
    s.Range("O13").Value2 = API_ApplySelection
    GoTo Finished
Failed:
    API_ApplySelection = "ERROR: " & Err.description
    If pending Then
        On Error Resume Next
        target.Value2 = saved
        MarkChanged True
        msg = GenerateCore(True)
        API_ApplySelection = API_ApplySelection & " 変更を取り消しました。"
    End If
Finished:
    Application.EnableEvents = oldEvents
End Function

Public Sub BEM_ApplySelection()
    Dim status As String
    status = API_ApplySelection()
    If left$(status, 6) = "ERROR:" Then MsgBox status, vbExclamation, "境界条件"
End Sub

Public Sub BEM_UpdateView()
    BEM_Preview
End Sub

Private Sub ClearMeshButtons(ByVal s As Worksheet)
    Dim i As Long
    For i = s.shapes.count To 1 Step -1
        If left$(s.shapes(i).name, 5) = "Pick_" Then s.shapes(i).Delete
    Next i
End Sub

Private Sub BindButton(ByVal button As shape, ByVal key As String, ByVal item As Long, ByVal part As Long)
    button.name = "Pick_" & item & "_" & part
    button.AlternativeText = key
    button.Placement = xlFreeFloating
    button.OnAction = "BEM_SelectMesh"
End Sub

Private Sub AddMeshButtons(ByVal s As Worksheet, ByVal item As Long, ByVal r As CBemRegion, ByVal edge As String, _
                           ByVal x0 As Double, ByVal y0 As Double, ByVal scaleX As Double, ByVal scaleY As Double, ByVal color As Long)
    Dim group As Collection, button As shape, p As Variant, q As Variant, e As Long, key As String
    Dim first As Long, last As Long, stride As Long, x As Double, y As Double, w As Double
    Set group = r.groups(edge): key = r.RegionName & "/" & edge
    e = CLng(group(MaxLong(1, (group.count + 2) \ 3)))
    If r.dimension = 2 Then
        stride = group.count
        If r.ShapeName = "CIRCLE" Then stride = MaxLong(1, Ceiling(group.count / 48#))
        For first = 1 To group.count Step stride
            last = MinLong(group.count, first + stride - 1)
            p = r.position(CLng(group(first)), -1)
            q = r.position(CLng(group(last)), 1)
            Set button = s.shapes.AddLine(x0 + p(0) * scaleX, y0 - p(1) * scaleY, x0 + q(0) * scaleX, y0 - q(1) * scaleY)
            button.line.weight = 7: button.line.ForeColor.RGB = color: button.line.Transparency = 0.96
            BindButton button, key, item, first
        Next first
        p = r.position(e, -0.25)
    Else
        p = MeshProjection(r.position(e, 1 / 3, 1 / 3))
    End If
    x = x0 + p(0) * scaleX: y = y0 - p(1) * scaleY
    w = IIf(item < 10, 17, 24)
    Set button = s.shapes.AddShape(msoShapeRoundedRectangle, x - w / 2, y - 8.5, w, 17)
    BindButton button, key, item, 0
    With button
        .Fill.ForeColor.RGB = color: .line.ForeColor.RGB = RGB(25, 55, 80): .line.weight = 0.9
        .Shadow.Visible = msoFalse
        .TextFrame.MarginTop = 0: .TextFrame.MarginBottom = 0: .TextFrame.MarginLeft = 0: .TextFrame.MarginRight = 0
        .TextFrame.Characters.text = CStr(item)
        .TextFrame.Characters.Font.color = RGB(25, 55, 80)
        .TextFrame.Characters.Font.Bold = True: .TextFrame.Characters.Font.Size = 9
        .TextFrame.HorizontalAlignment = xlHAlignCenter: .TextFrame.VerticalAlignment = xlVAlignCenter
    End With
End Sub

Public Function API_SelectMeshButton(ByVal buttonName As String) As String
    Dim items As Variant
    On Error GoTo Failed
    If left$(buttonName, 5) <> "Pick_" Then Fail "図の境界番号を選択してください。"
    items = Split(WS("メッシュ表示").shapes(buttonName).AlternativeText, "/")
    If UBound(items) <> 1 Then Fail "表示を更新してください。"
    API_SelectMeshButton = SelectMeshGroup(CStr(items(0)), CStr(items(1)))
    Exit Function
Failed:
    API_SelectMeshButton = "ERROR: " & Err.description
End Function

Public Sub BEM_SelectMesh()
    Dim result As String: result = API_SelectMeshButton(CStr(Application.Caller))
    If left$(result, 6) = "ERROR:" Then WS("メッシュ表示").Range("O13").Value2 = mid$(result, 8)
End Sub

Private Sub DrawSymbol(ByVal chart As Excel.chart, ByVal r As CBemRegion, ByVal edge As String, ByVal rule As Variant, ByVal x0 As Double, ByVal y0 As Double, ByVal scaleX As Double, ByVal scaleY As Double)
    Dim e As Long, p As Variant, v As Variant, x As Double, y As Double, dx As Double, dy As Double, length As Double, mark As shape
    e = CLng(r.groups(edge)((r.groups(edge).count + 1) \ 2))
    p = r.CollocationPoint(e, 0): v = AppliedValues(r, rule, e, 0)
    x = x0 + p(0) * scaleX: y = y0 - p(1) * scaleY
    If rule(0)(0) = "u" Or rule(0)(1) = "u" Then
        Set mark = chart.shapes.AddShape(msoShapeIsoscelesTriangle, x - 6, y, 12, 11)
        mark.Fill.ForeColor.RGB = RGB(0, 107, 108): mark.line.Visible = msoFalse
        If rule(0)(0) = "u" Then mark.rotation = 90: mark.left = x - 12: mark.Top = y - 5
    End If
    If rule(0)(0) = "t" Then dx = v(0)
    If rule(0)(1) = "t" Then dy = v(1)
    length = Sqr(dx * dx + dy * dy)
    If length > 0 Then
        Set mark = chart.shapes.AddLine(x - 11 * dx / length, y + 11 * dy / length, x + 11 * dx / length, y - 11 * dy / length)
        With mark.line
            .ForeColor.RGB = RGB(217, 92, 21): .weight = 2.5
            .EndArrowheadStyle = msoArrowheadTriangle
        End With
    End If
End Sub

Public Sub RefreshMeshEditor(ByVal chart As Excel.chart)
    Dim s As Worksheet, id As Variant, edge As Variant, r As CBemRegion, rule As Variant
    Dim item As Long, kind As String, materials As Object, colors As Variant, water As shape, level As Double
    Dim x0 As Double, y0 As Double, scaleX As Double, scaleY As Double, j As Long
    Set s = WS("メッシュ表示"): Set materials = CreateObject("Scripting.Dictionary")
    colors = Array(RGB(207, 235, 229), RGB(255, 223, 169), RGB(219, 224, 250), RGB(250, 212, 204), RGB(224, 235, 193))
    chart.Refresh
    With chart.PlotArea
        scaleX = .InsideWidth / (chart.axes(xlCategory).MaximumScale - chart.axes(xlCategory).MinimumScale)
        scaleY = .InsideHeight / (chart.axes(xlValue).MaximumScale - chart.axes(xlValue).MinimumScale)
        x0 = .InsideLeft - chart.axes(xlCategory).MinimumScale * scaleX
        y0 = .InsideTop + chart.axes(xlValue).MaximumScale * scaleY
        If CurrentDimension() = 2 And TextAt(s, 16, 18) <> "" Then
            level = y0 - NumberAt(s, 16, 18) * scaleY
            If level >= .InsideTop And level <= .InsideTop + .InsideHeight Then
                Set water = chart.shapes.AddLine(.InsideLeft, level, .InsideLeft + .InsideWidth, level)
                water.line.ForeColor.RGB = RGB(38, 160, 215): water.line.DashStyle = msoLineDash: water.line.weight = 1.7
            Else
                s.Range("A3").Value2 = s.Range("A3").Value2 & " 参考水位は図の範囲外です。"
            End If
        End If
    End With
    For Each id In Models.keys
        Set r = Models(id)
        If Not materials.Exists(r.MaterialId) Then materials.Add r.MaterialId, colors(materials.count Mod 5)
        For Each edge In r.groups.keys
            item = item + 1: kind = ""
            If r.InterfaceGroups.Exists(edge) Then
                kind = "接合"
            Else
                rule = r.RuleFor(CStr(edge))
                For j = 0 To r.dimension - 1
                    kind = kind & rule(0)(j)
                Next j
                If rule(2) Then kind = "p"
                If rule(3) > 0 Then kind = kind & " (線形)"
                If r.dimension = 2 And item <= 150 Then DrawSymbol chart, r, CStr(edge), rule, x0, y0, scaleX, scaleY
            End If
            If item <= 150 Then AddMeshButtons s, item, r, CStr(edge), x0 + chart.parent.left, y0 + chart.parent.Top, scaleX, scaleY, materials(r.MaterialId)
            With s.Cells(20 + item, 15).Resize(1, 5)
                .Value2 = Array(item, id, edge, r.MaterialId, kind)
                .interior.color = IIf(item Mod 2 = 0, RGB(236, 243, 247), vbWhite)
                .Cells(1, 4).interior.color = materials(r.MaterialId)
                .HorizontalAlignment = xlCenter: .Font.name = "Yu Gothic": .Font.Size = 10: .ShrinkToFit = True
            End With
        Next edge
    Next id
    s.Range("O6").Value2 = "図の番号または下の一覧から選択"
    If CurrentDimension() = 3 Then
        s.Range("A4").Value2 = "3D 投影図です。境界条件の一覧は X、Y、Z の順です。接合面は「接合」で設定します。"
    Else
        s.Range("A4").Value2 = "三角は拘束、橙の矢印は表面力の向き、水色の破線は参考水位です。記号は先頭150境界の代表点に表示。"
    End If
    RememberMeshView
End Sub


