Attribute VB_Name = "BEM_Record"
Option Explicit

Public Sub SetupRecord()
    Dim s As Worksheet, navy As Long, tint As Long, ink As Long, i As Long, fields As Variant, col As String
    navy = RGB(25, 55, 80): tint = RGB(235, 244, 248): ink = RGB(30, 61, 84)
    Set s = WS("精度確認")
    With s
        .Range("B18:F33").UnMerge: .Range("B18:F33").Clear
        .Range("B18:F33").Font.name = "Yu Gothic": .Range("B18:F33").Font.Size = 10
        .rows("18:33").RowHeight = 22: .rows(15).RowHeight = 31
        PanelButton .Range("D15:E15"), "BEM_SaveSnapshot", "ブックのコピーを保存", RGB(39, 91, 124)
        PanelButton .Range("F15"), "BEM_ExportSummary", "計算概要を PDF に保存", RGB(39, 91, 124)
        PanelText .Range("B18:F18"), "解析条件と結果    /    計算概要", navy, vbWhite, True
        .Range("B19").Value2 = "表示単位": .Range("C19").Value2 = "m / kPa"
        .Range("C19").Validation.Delete
        .Range("C19").Validation.Add xlValidateList, xlValidAlertStop, xlBetween, "m / kPa,mm / MPa"
        .Range("C19").interior.color = RGB(255, 243, 203): .Range("C19").Font.color = RGB(13, 70, 144)
        PanelText .Range("D19:F19"), "MPa = N/mm^2。解析の入力・保存は m / kPa 固定です。", tint, ink
        .Range("B20").Value2 = "次元・平面状態": .Range("C20:D20").Merge
        .Range("C20").Formula = "='操作'!B5&IF('操作'!B5=""2D"",""  /  ""&'操作'!B6,"""")"
        .Range("E20").Value2 = "要素次数": .Range("F20").Formula = "='操作'!B7"
        .Range("B21").Value2 = "境界要素数": .Range("C21").Formula = "='操作'!B19"
        .Range("D21").Value2 = "自由度": .Range("E21").Formula = "='操作'!B21"
        .Range("F21").Formula = "=""指定演算  ""&'操作'!B13"
        .Range("B22").Value2 = "計算状態": .Range("C22:F22").Merge: .Range("C22").Formula = "='操作'!B22"
        .Range("B23").Value2 = "精度の確認": .Range("C23:F23").Merge: .Range("C23").Formula = "='ホーム'!H6"
        PanelText .Range("B24:F24"), "先頭の評価点    /    すべての点は「内点結果」に表示", navy, vbWhite, True
        .Range("B25").Value2 = "領域・評価点": .Range("C25:D25").Merge
        .Range("C25").Formula = "=IF('内点結果'!A6="""",""指定なし"",'内点結果'!A6&""  /  ""&'内点結果'!B6)"
        .Range("E25").Value2 = "積分判定": .Range("F25").Formula = "=IF('内点結果'!A6="""",""―"",'内点結果'!P6)"
        fields = Array("ux", "uy", "uz", "σxx", "σyy", "σzz", "τxy", "τyz", "τzx")
        Dim headerRow As Long, outputCol As Long
        For i = 0 To 8
            col = Chr$(70 + i): headerRow = 26 + 2 * (i \ 3): outputCol = 3 + (i Mod 3)
            .Cells(headerRow, outputCol).Value2 = fields(i)
            .Cells(headerRow + 1, outputCol).Formula = "=IF(OR(ISBLANK('内点結果'!" & col & "6),NOT(ISNUMBER('内点結果'!" & col & "6)),ISNUMBER(SEARCH(""旧入力"",C22))),""―"",'内点結果'!" & col & "6*IF(C19=""m / kPa"",1," & IIf(i < 3, "1000", "0.001") & "))"
        Next i
        .Range("B26").Value2 = "変位": .Range("B28").Value2 = "垂直応力": .Range("B30").Value2 = "せん断応力"
        .Range("B26:F26,B28:F28,B30:F30").interior.color = tint
        .Range("B26:F26,B28:F28,B30:F30").Font.Bold = True
        .Range("B27:F27,B29:F29,B31:F31").NumberFormat = "0.00000E+00"
        .Range("C26:E31").HorizontalAlignment = xlCenter
        .Range("F27").Formula = "=IF(C19=""m / kPa"",""m"",""mm"")"
        .Range("F29,F31").Formula = "=IF(C19=""m / kPa"",""kPa"",""MPa"")"
        PanelText .Range("B33:F33"), "数値上の判定です。設計上の許容値や物理的な安全性は別途確認してください。", tint, ink
        .Range("B19:F33").VerticalAlignment = xlCenter
        .PageSetup.PrintArea = "$B$2:$F$33": .PageSetup.Orientation = xlPortrait
        .PageSetup.Zoom = False: .PageSetup.FitToPagesWide = 1: .PageSetup.FitToPagesTall = 1
        Dim b As shape
        For Each b In .shapes: b.DrawingObject.PrintObject = False: Next b
    End With
End Sub

Public Function API_SaveRecord(ByVal path As String, ByVal pdf As Boolean) As String
    On Error GoTo Failed
    Dim fso As Object, key As String
    If Busy Then Fail "計算中は保存できません。"
    Set fso = CreateObject("Scripting.FileSystemObject")
    If LCase$(fso.GetExtensionName(path)) <> IIf(pdf, "pdf", "xlsm") Then Fail "拡張子を確認してください。"
    If fso.FileExists(path) Then Fail "既にファイルがあります。別の名前を指定してください。"
    If pdf Then
        key = InputFingerprint()
        If key <> LastSolvedFingerprint And key <> LastImportFingerprint Then Fail "再解析または結果取込の後に計算概要を保存してください。"
        If WS("精度確認").Range("C19").Value2 <> "m / kPa" And WS("精度確認").Range("C19").Value2 <> "mm / MPa" Then Fail "表示単位を選択してください。"
        WS("ホーム").Calculate
        WS("精度確認").Calculate
        WS("精度確認").ExportAsFixedFormat xlTypePDF, path, xlQualityStandard, False, False
    Else
        ThisWorkbook.SaveCopyAs path
    End If
    API_SaveRecord = "OK: " & path
    Exit Function
Failed:
    API_SaveRecord = "ERROR: " & Err.description
End Function

Private Sub ChooseRecord(ByVal pdf As Boolean)
    Dim path As Variant, result As String
    path = Application.GetSaveAsFilename("BEM_" & Format$(Now, "yyyymmdd_hhnnss") & IIf(pdf, ".pdf", ".xlsm"), IIf(pdf, "PDF (*.pdf),*.pdf", "Excel (*.xlsm),*.xlsm"))
    If VarType(path) = vbBoolean Then Exit Sub
    result = API_SaveRecord(CStr(path), pdf)
    If left$(result, 6) = "ERROR:" Then MsgBox result, vbExclamation
End Sub

Public Sub BEM_SaveSnapshot()
    ChooseRecord False
End Sub

Public Sub BEM_ExportSummary()
    ChooseRecord True
End Sub

