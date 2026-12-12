Option Explicit

Private Sub Workbook_Open()
    ApplyDimension
    On Error Resume Next
    RememberMeshView
End Sub

Private Sub Workbook_SheetBeforeDoubleClick(ByVal Sh As Object, ByVal Target As Range, Cancel As Boolean)
    Dim status As String
    If Sh.Name <> "メッシュ表示" Or Busy Or Target.CountLarge <> 1 Then Exit Sub
    If Target.Row < 21 Or Target.Column < 15 Or Target.Column > 19 Then Exit Sub
    If Sh.Cells(Target.Row, 15).Value2 = "" Then Exit Sub
    Cancel = True
    status = SelectMeshGroup(TextAt(Sh, Target.Row, 16), TextAt(Sh, Target.Row, 17))
    If Left$(status, 6) = "ERROR:" Then Sh.Range("O13").Value2 = Mid$(status, 8)
End Sub

Private Sub Workbook_SheetChange(ByVal Sh As Object, ByVal Target As Range)
    If Busy Then Exit Sub
    Select Case Sh.Name
    Case "断面比較"
        If Not Intersect(Target, Sh.Range("B4:K4,B6:G6,A26:K226,M1:N226")) Is Nothing Then InvalidateSection
    Case "分布図"
        If Not Intersect(Target, Sh.Range("F4:K4,P4:U4,Z4:AC4,F31:J31,O31:S31,X31:AB31,AH31:AM31")) Is Nothing Then InvalidateView
    Case "操作"
        If Intersect(Target, Sh.Range("B5:B13,B34:B43,B49:B61,B63:B65")) Is Nothing Then Exit Sub
        MarkChanged
        If Not Intersect(Target, Sh.Range("B5")) Is Nothing Then ApplyDimension
    Case "境界条件"
        If Target.row + Target.Rows.Count - 1 < FIRST_ROW Then Exit Sub
        MarkChanged True
    Case "材料", "領域", "輪郭2D", "接合", "評価点"
        If Target.row + Target.Rows.Count - 1 < FIRST_ROW Then Exit Sub
        MarkChanged
    End Select
End Sub
