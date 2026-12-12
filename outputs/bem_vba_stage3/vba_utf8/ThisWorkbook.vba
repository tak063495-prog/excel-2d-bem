Option Explicit

Private Sub Workbook_Open()
    ApplyDimension
End Sub

Private Sub Workbook_SheetChange(ByVal Sh As Object, ByVal Target As Range)
    If Busy Then Exit Sub
    Select Case Sh.Name
    Case "分布図"
        If Not Intersect(Target, Sh.Range("F4:K4,P4:U4,Z4:AC4")) Is Nothing Then InvalidateView
    Case "操作"
        If Intersect(Target, Sh.Range("B5:B13,B34:B43,B49:B61,B63:B64")) Is Nothing Then Exit Sub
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
