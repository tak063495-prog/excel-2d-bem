VERSION 1.0 CLASS
BEGIN
  MultiUse = -1  'True
END
Attribute VB_Name = "ThisWorkbook"
Attribute VB_GlobalNameSpace = False
Attribute VB_Creatable = False
Attribute VB_PredeclaredId = True
Attribute VB_Exposed = True
Option Explicit

Private Sub Workbook_Open()
    ApplyDimension
    On Error Resume Next
    RememberMeshView
End Sub

Private Sub Workbook_SheetBeforeDoubleClick(ByVal Sh As Object, ByVal Target As Range, Cancel As Boolean)
    Dim status As String
    If Sh.Name <> "ÉÅÉbÉVÉÖï\é¶" Or Busy Or Target.CountLarge <> 1 Then Exit Sub
    If Target.row < 21 Or Target.column < 15 Or Target.column > 19 Then Exit Sub
    If Sh.Cells(Target.row, 15).Value2 = "" Then Exit Sub
    Cancel = True
    status = SelectMeshGroup(TextAt(Sh, Target.row, 16), TextAt(Sh, Target.row, 17))
    If left$(status, 6) = "ERROR:" Then Sh.Range("O13").Value2 = mid$(status, 8)
End Sub

Private Sub Workbook_SheetChange(ByVal Sh As Object, ByVal Target As Range)
    If Busy Then Exit Sub
    Select Case Sh.Name
    Case "ífñ î‰är"
        If Not Intersect(Target, Sh.Range("B4:K4,B6:G6,A26:K226,M1:N226")) Is Nothing Then InvalidateSection
    Case "ï™ïzê}"
        If Not Intersect(Target, Sh.Range("F4:K4,P4:U4,Z4:AC4,F31:J31,O31:S31,X31:AB31,AH31:AM31")) Is Nothing Then InvalidateView
    Case "ëÄçÏ"
        If Intersect(Target, Sh.Range("B5:B13,B34:B43,B49:B61,B63:B65")) Is Nothing Then Exit Sub
        MarkChanged
        If Not Intersect(Target, Sh.Range("B5")) Is Nothing Then ApplyDimension
    Case "ã´äEèåè"
        If Target.row + Target.Rows.Count - 1 < FIRST_ROW Then Exit Sub
        MarkChanged True
    Case "çﬁóø", "óÃàÊ", "ó÷äs2D", "ê⁄çá", "ï]âøì_"
        If Target.row + Target.Rows.Count - 1 < FIRST_ROW Then Exit Sub
        MarkChanged
    End Select
End Sub

