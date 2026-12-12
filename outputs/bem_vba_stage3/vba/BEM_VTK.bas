Attribute VB_Name = "BEM_VTK"
Option Explicit
Public Function ResultantJSON(ByVal sr As CSolveRegion) As String
    ResultantJSON = sr.ForceJSON
End Function

Public Sub MeasureEquilibrium(ByVal sr As CSolveRegion)
    Dim rule As CIntegrationRule, geom As CElementData, prepared As CElementRule
    Dim w() As Double, shape() As Double, t() As Double, x() As Double
    Dim force(1 To 3) As Double, moment(1 To 3) As Double, df(1 To 3) As Double, arm(1 To 3) As Double
    Dim fc(1 To 3) As Double, mc(1 To 3) As Double, tractionScale As Double, e As Long, i As Long, j As Long, l As Long
    Dim d As Long, value As Double, parts As Collection, momentParts As Collection
    d = sr.Ref.dimension: t = sr.t: Set rule = RegularRule(d, IIf(d = 2, 32, 16))
    For e = 0 To sr.Ref.elements.count - 1
        Set geom = sr.Geometries(e + 1): Set prepared = New CElementRule: prepared.Initialize geom, rule
        w = prepared.weight: shape = prepared.n: x = prepared.xyz
        For i = 1 To prepared.count
            For j = 1 To d
                value = 0
                For l = 1 To sr.Ref.FieldCount: value = value + shape(i, l) * t((e * sr.Ref.FieldCount + l - 1) * d + j): Next l
                df(j) = w(i) * value: arm(j) = x(i, j)
                CompensatedAdd force(j), fc(j), df(j)
            Next j
            tractionScale = tractionScale + Sqr(df(1) ^ 2 + df(2) ^ 2 + df(3) ^ 2)
            CompensatedAdd moment(1), mc(1), arm(2) * df(3) - arm(3) * df(2)
            CompensatedAdd moment(2), mc(2), arm(3) * df(1) - arm(1) * df(3)
            CompensatedAdd moment(3), mc(3), arm(1) * df(2) - arm(2) * df(1)
        Next i
    Next e
    Set parts = New Collection: Set momentParts = New Collection
    For j = 1 To d: parts.Add JNum(force(j)): Next j
    For j = 1 To 3: momentParts.Add JNum(moment(j)): Next j
    sr.ForceJSON = "[" & JoinCollection(parts, ",") & "]"
    sr.ForceRatio = 0: sr.MomentRatio = 0
    If tractionScale > 0 Then
        sr.ForceRatio = Sqr(force(1) ^ 2 + force(2) ^ 2 + force(3) ^ 2) / tractionScale
        sr.MomentRatio = Sqr(moment(1) ^ 2 + moment(2) ^ 2 + moment(3) ^ 2) / tractionScale / sr.MeshScale
    End If
    sr.BalanceJSON = "{""force_ratio"":" & JNum(sr.ForceRatio) & ",""moment_ratio"":" & JNum(sr.MomentRatio) & ",""moment_xyz"":[" & JoinCollection(momentParts, ",") & "],""moment_units"":" & JQuote(IIf(d = 2, "kN m/m", "kN m")) & ",""arm_origin_m"":[" & JNum(sr.FrameOrigin(0)) & "," & JNum(sr.FrameOrigin(1)) & "," & JNum(sr.FrameOrigin(2)) & "],""traction_norm_integral"":" & JNum(tractionScale) & ",""length_m"":" & JNum(sr.MeshScale) & "}"
End Sub
Public Sub SaveBoundaryVTK(ByVal sr As CSolveRegion, ByVal folder As String)
    Dim r As CBemRegion, lines As Collection, cols As Collection, ids As Variant, point As Variant, geomParams As Variant
    Dim shape(1 To 6) As Double, u() As Double, t() As Double, values() As Double, data(1 To 3) As Double
    Dim e As Long, i As Long, j As Long, l As Long, ng As Long, d As Long, cellType As Long, position As Long, axis As Long, kind As Long, permutation As Variant
    Dim fso As Object, a As Double, b As Double, vectorTitle As String
    Set r = sr.Ref: d = r.dimension: ids = r.elements(1): ng = UBound(ids) + 1: u = sr.u: t = sr.t: Set lines = New Collection
    lines.Add "# vtk DataFile Version 3.0": lines.Add "Unified elasticity boundary, discontinuous fields": lines.Add "ASCII": lines.Add "DATASET UNSTRUCTURED_GRID"
    lines.Add "POINTS " & r.elements.count * ng & " double"
    For Each ids In r.elements
        For i = 0 To UBound(ids)
            point = r.vertices(ids(i) + 1): lines.Add JNum(point(0)) & " " & JNum(point(1)) & " " & JNum(point(2))
        Next i
    Next ids
    permutation = Array(0, 1, 2, 3, 4, 5)
    If d = 2 Then
        cellType = IIf(r.ElementOrder = 2, 21, 3)
        If r.ElementOrder = 2 Then permutation = Array(0, 2, 1)
    Else
        cellType = IIf(r.ElementOrder = 2, 22, 5)
    End If
    lines.Add "CELLS " & r.elements.count & " " & (ng + 1) * r.elements.count
    For e = 0 To r.elements.count - 1
        Set cols = New Collection: cols.Add CStr(ng)
        For i = 0 To ng - 1: cols.Add CStr(e * ng + permutation(i)): Next i
        lines.Add JoinCollection(cols, " ")
    Next e
    lines.Add "CELL_TYPES " & r.elements.count
    For e = 0 To r.elements.count - 1: lines.Add CStr(cellType): Next e
    lines.Add "POINT_DATA " & ng * r.elements.count
    geomParams = Array(Array(0#, 0#), Array(1#, 0#), Array(0#, 1#), Array(0.5, 0#), Array(0.5, 0.5), Array(0#, 0.5))
    For kind = 0 To 1
        If kind = 0 Then values = u: vectorTitle = "displacement_m" Else values = t: vectorTitle = "traction_kPa"
        lines.Add "VECTORS " & vectorTitle & " double"
        For e = 0 To r.elements.count - 1
            For i = 0 To ng - 1
                If d = 2 Then a = -1 + 2 * i / (ng - 1): b = 0 Else a = geomParams(i)(0): b = geomParams(i)(1)
                FieldShape d, r.ElementOrder, a, b, shape
                For j = 1 To 3
                    data(j) = 0
                    If j <= d Then For l = 1 To r.FieldCount: data(j) = data(j) + shape(l) * values((e * r.FieldCount + l - 1) * d + j): Next l
                Next j
                lines.Add JNum(data(1)) & " " & JNum(data(2)) & " " & JNum(data(3))
            Next i
        Next e
    Next kind
    Set fso = CreateObject("Scripting.FileSystemObject"): WriteUTF8 fso.BuildPath(folder, r.RegionName & "_boundary.vtk"), JoinCollection(lines, vbLf) & vbLf
End Sub

