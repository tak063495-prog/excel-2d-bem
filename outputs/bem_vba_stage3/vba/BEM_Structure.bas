Attribute VB_Name = "BEM_Structure"
Option Explicit

Public Sub SetupStructuralFields()
    With WS("境界条件")
        .Range("A3").Value2 = "u 変位[m] ／ t 表面力[kPa] ／ p 法線圧[kPa]（C列、正で内向き）。ALLより境界名を優先。"
        .Range("A4").Value2 = "線形分布は I に軸、D/F/H に最小座標側、J/K/L に最大座標側の値。終値の空欄は一定。p は D と J のみ。"
        .Range("I5:L5").Value2 = Array("分布軸", "終値 X / p", "終値 Y", "終値 Z")
        .columns("I:L").ColumnWidth = 15
        .Range("I5:L5").Font.Bold = True
        .Range("I5:L5").interior.color = RGB(19, 84, 98)
        .Range("I5:L5").Font.color = vbWhite
        .Range("I6:L25").interior.color = RGB(235, 247, 245)
        With .Range("C6:C10005").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "u,t,p"
        End With
        With .Range("I6:I10005").Validation
            .Delete: .Add xlValidateList, xlValidAlertStop, xlBetween, "X,Y,Z"
        End With
    End With
    With WS("内点結果")
        .Range("R5:S5").Value2 = Array("von Mises [kPa]", "最大せん断 [kPa]")
        .columns("R:S").ColumnWidth = 20
        .Range("R5:S5").interior.color = RGB(19, 84, 98)
        .Range("R5:S5").Font.color = vbWhite
        .Range("R5:S5").Font.Bold = True
    End With
End Sub

Public Function StructuralRule(ByVal s As Worksheet, ByVal row As Long, ByVal r As CBemRegion, ByVal boundary As String) As Variant
    Dim kinds As Variant, values As Variant, endValues As Variant, isPressure As Boolean
    Dim axis As Long, j As Long, col As Long, label As String, kind As String, ctx As String
    Dim e As Variant, group As Variant, ids As Variant, id As Variant, lo As Double, hi As Double, coord As Double, hasEnd As Boolean
    ctx = "境界条件 行" & row & "  "
    kinds = Array("t", "t", "t"): values = Array(0#, 0#, 0#)
    isPressure = LCase$(TextAt(s, row, 3)) = "p"
    For j = 0 To IIf(isPressure, 2, r.dimension - 1)
        col = 3 + 2 * j: kind = LCase$(TextAt(s, row, col))
        If isPressure Then
            If j = 0 Then
                values(0) = NumberAt(s, row, 4)
            ElseIf (kind <> "t" And kind <> "") Or ZeroIfBlank(s, row, col + 1) <> 0 Then
                Fail ctx & "法線圧と他成分の指定は併用できません。"
            End If
        Else
            If kind <> "u" And kind <> "t" Then Fail ctx & "種別はu、t、またはC列のpです。"
            kinds(j) = kind: values(j) = NumberAt(s, row, col + 1)
        End If
    Next j
    label = UCase$(TextAt(s, row, 9))
    If label <> "" Then
        axis = InStr(1, "XYZ", label, vbBinaryCompare)
        If Len(label) <> 1 Or axis < 1 Or axis > r.dimension Then Fail ctx & "分布軸が不正です。"
    End If
    endValues = values
    For j = 0 To 2
        If TextAt(s, row, 10 + j) <> "" Then
            If axis = 0 Or j >= r.dimension Or (isPressure And j > 0) Then Fail ctx & "分布軸と終値の成分を確認してください。"
            endValues(j) = NumberAt(s, row, 10 + j): hasEnd = True
        End If
    Next j
    If axis > 0 Then
        If Not hasEnd Then Fail ctx & "線形分布には終値が必要です。"
        lo = 1E+200: hi = -1E+200
        For Each group In r.groups.keys
            If boundary = "ALL" Or group = boundary Then
                For Each e In r.groups(group)
                    ids = r.elements(e + 1)
                    For Each id In ids
                        coord = r.vertices(id + 1)(axis - 1)
                        If coord < lo Then lo = coord
                        If coord > hi Then hi = coord
                    Next id
                Next e
            End If
        Next group
        If hi <= lo Then Fail ctx & "指定軸の境界幅がゼロです。"
    End If
    StructuralRule = Array(kinds, values, isPressure, axis, endValues, lo, hi)
End Function

Public Function AppliedValues(ByVal r As CBemRegion, ByVal rule As Variant, ByVal e As Long, ByVal localIndex As Long) As Variant
    Dim v As Variant, axis As Long, a As Double, b As Double, jac As Double, p As Variant, ratio As Double, j As Long
    v = rule(1): axis = rule(3)
    If axis > 0 Or rule(2) Then FieldParameters r.dimension, r.ElementOrder, localIndex, a, b
    If axis > 0 Then
        p = r.LocalPosition(e, a, b)
        ratio = ((r.origin(axis - 1) - rule(5)) + p(axis - 1)) / (rule(6) - rule(5))
        For j = 0 To r.dimension - 1
            v(j) = v(j) + ratio * (rule(4)(j) - v(j))
        Next j
    End If
    If rule(2) Then v = Mul3(r.Differential(e, a, b, jac), -v(0))
    AppliedValues = v
End Function

' Principal stress spread from the deviator of the full 3D stress tensor.
Public Function StressMeasures(ByVal sx As Double, ByVal sy As Double, ByVal sz As Double, ByVal xy As Double, ByVal yz As Double, ByVal zx As Double) As Variant
    Dim mean As Double, p As Double, det As Double, theta As Double, delta As Double
    mean = (sx + sy + sz) / 3
    sx = sx - mean: sy = sy - mean: sz = sz - mean
    p = Sqr((sx * sx + sy * sy + sz * sz + 2 * (xy * xy + yz * yz + zx * zx)) / 6)
    If p = 0 Then StressMeasures = Array(0#, 0#): Exit Function
    sx = sx / p: sy = sy / p: sz = sz / p: xy = xy / p: yz = yz / p: zx = zx / p
    det = (sx * sy * sz + 2 * xy * yz * zx - sx * yz * yz - sy * zx * zx - sz * xy * xy) / 2
    If det > 1 Then det = 1
    If det < -1 Then det = -1
    theta = Application.WorksheetFunction.Acos(det) / 3
    delta = p * (Cos(theta) - Cos(theta + 8 * Atn(1) / 3))
    StressMeasures = Array(3 * p, delta)
End Function

Public Sub WriteMeasures(ByVal data As Variant, ByVal count As Long)
    Dim i As Long, v As Variant, result() As Variant
    If count = 0 Then Exit Sub
    ReDim result(1 To count, 1 To 2)
    For i = 1 To count
        If CBool(data(i, 17)) Then
            v = StressMeasures(data(i, 9), data(i, 10), data(i, 11), data(i, 12), data(i, 13), data(i, 14))
            result(i, 1) = v(0): result(i, 2) = v(1)
        Else
            result(i, 1) = "取得不可": result(i, 2) = "取得不可"
        End If
    Next i
    With WS("内点結果").Range("R6").Resize(count, 2)
        .Value2 = result: .NumberFormat = "0.000000E+00"
    End With
End Sub

