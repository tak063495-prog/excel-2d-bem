Attribute VB_Name = "BEM_Mesh"
Option Explicit
Public Const PI As Double = 3.14159265358979

Public Sub CompensatedAdd(ByRef total As Double, ByRef compensation As Double, ByVal value As Double)
    Dim adjusted As Double, updated As Double
    adjusted = value - compensation: updated = total + adjusted
    compensation = (updated - total) - adjusted: total = updated
End Sub
Public Function Add3(ByVal a As Variant, ByVal b As Variant) As Variant
    Add3 = Array(a(0) + b(0), a(1) + b(1), a(2) + b(2))
End Function
Public Function Sub3(ByVal a As Variant, ByVal b As Variant) As Variant
    Sub3 = Array(a(0) - b(0), a(1) - b(1), a(2) - b(2))
End Function
Public Function Mul3(ByVal a As Variant, ByVal factor As Double) As Variant
    Mul3 = Array(a(0) * factor, a(1) * factor, a(2) * factor)
End Function
Public Function Dot3(ByVal a As Variant, ByVal b As Variant) As Double
    Dot3 = a(0) * b(0) + a(1) * b(1) + a(2) * b(2)
End Function
Public Function Norm3(ByVal a As Variant) As Double
    Norm3 = Sqr(Dot3(a, a))
End Function
Public Function Cross3(ByVal a As Variant, ByVal b As Variant) As Variant
    Cross3 = Array(a(1) * b(2) - a(2) * b(1), a(2) * b(0) - a(0) * b(2), a(0) * b(1) - a(1) * b(0))
End Function
Private Function ArcPoint(ByVal r As CBemRegion, ByVal theta As Double) As Variant
    ArcPoint = Array(r.origin(0) + r.radius * Cos(theta), r.origin(1) + r.radius * Sin(theta), 0#)
End Function
Public Function SpherePoint(ByVal r As CBemRegion, ByVal theta As Double, ByVal phi As Double) As Variant
    SpherePoint = Add3(r.origin, Array(r.radius * Sin(phi) * Cos(theta), r.radius * Sin(phi) * Sin(theta), r.radius * Cos(phi)))
End Function
Private Function ProjectMid(ByVal r As CBemRegion, ByVal a As Variant, ByVal b As Variant) As Variant
    Dim p As Variant, v As Variant
    p = Mul3(Add3(a, b), 0.5)
    If r.ShapeName = "SPHERE" Then
        v = Sub3(p, r.origin)
        If Norm3(v) < r.ModelScale * 0.00000000001 Then Fail "球の分割が粗すぎます。"
        p = Add3(r.origin, Mul3(v, r.radius / Norm3(v)))
    End If
    ProjectMid = p
End Function
Private Sub Segment(ByVal r As CBemRegion, ByVal a As Variant, ByVal b As Variant, ByVal boundary As String, Optional ByVal curvedMid As Variant)
    Dim ia As Long, ib As Long, im As Long, p As Variant
    ia = r.NodeId(a): ib = r.NodeId(b)
    If r.ElementOrder = 2 Then
        If IsMissing(curvedMid) Then p = Mul3(Add3(a, b), 0.5) Else p = curvedMid
        im = r.NodeId(p)
        r.PushElement Array(ia, im, ib), boundary
    Else
        r.PushElement Array(ia, ib), boundary
    End If
End Sub
Private Sub Triangle(ByVal r As CBemRegion, ByVal a As Variant, ByVal b As Variant, ByVal c As Variant, ByVal outward As Variant, ByVal boundary As String)
    Dim ids As Variant, tmp As Variant, n As Variant
    n = Cross3(Sub3(b, a), Sub3(c, a))
    If Dot3(n, outward) < 0 Then tmp = b: b = c: c = tmp
    If r.ElementOrder = 2 Then
        ids = Array(r.NodeId(a), r.NodeId(b), r.NodeId(c), r.NodeId(ProjectMid(r, a, b)), r.NodeId(ProjectMid(r, b, c)), r.NodeId(ProjectMid(r, c, a)))
    Else
        ids = Array(r.NodeId(a), r.NodeId(b), r.NodeId(c))
    End If
    r.PushElement ids, boundary
End Sub

Public Sub GenerateGeometry(ByVal r As CBemRegion, Optional ByVal refinement As Long = 1)
    Dim nx As Long, ny As Long, nz As Long, i As Long, j As Long, k As Long
    Dim a As Variant, b As Variant, c As Variant, d As Variant, u As Variant, v As Variant
    Dim corners As Variant, labels As Variant, axis As Long, side As Long, axes As Variant
    Dim nu As Long, nv As Long, t As Double, ph As Double, n As Variant, boundary As String, swap As Variant, clockwise As Boolean
    nx = r.Divisions(0): ny = r.Divisions(1): nz = r.Divisions(2)
    Select Case r.ShapeName
    Case "RECT"
        corners = Array(Array(0#, 0#, 0#), Array(r.Sizes(0), 0#, 0#), Array(r.Sizes(0), r.Sizes(1), 0#), Array(0#, r.Sizes(1), 0#))
        labels = Array("BOTTOM", "RIGHT", "TOP", "LEFT")
        For side = 0 To 3
            nu = nx: If side Mod 2 = 1 Then nu = ny
            a = Add3(r.origin, corners(side)): b = Add3(r.origin, corners((side + 1) Mod 4))
            For i = 0 To nu - 1
                u = Add3(a, Mul3(Sub3(b, a), i / nu)): v = Add3(a, Mul3(Sub3(b, a), (i + 1) / nu))
                Segment r, u, v, CStr(labels(side))
            Next i
        Next side
    Case "CIRCLE"
        For i = 0 To nx - 1
            a = ArcPoint(r, 2 * PI * i / nx): b = ArcPoint(r, 2 * PI * ((i + 1) Mod nx) / nx)
            Segment r, a, b, "OUTER", ArcPoint(r, 2 * PI * (i + 0.5) / nx)
        Next i
    Case "POLYGON"
        corners = ReadPolygon(r)
        clockwise = PolygonArea(corners) < 0
        For side = 0 To UBound(corners)
            a = corners(side): b = corners((side + 1) Mod (UBound(corners) + 1))
            If clockwise Then swap = a: a = b: b = swap
            nu = Ceiling(Norm3(Sub3(b, a)) / MeshSize())
            If nx > 0 Then nu = nx Else nu = nu * refinement
            For i = 0 To nu - 1
                Segment r, Add3(a, Mul3(Sub3(b, a), i / nu)), Add3(a, Mul3(Sub3(b, a), (i + 1) / nu)), "EDGE" & CStr(side + 1)
            Next i
        Next side
    Case "BOX"
        labels = Array("XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX")
        For axis = 0 To 2
            Select Case axis
            Case 0: axes = Array(1, 2): nu = ny: nv = nz
            Case 1: axes = Array(0, 2): nu = nx: nv = nz
            Case 2: axes = Array(0, 1): nu = nx: nv = ny
            End Select
            For side = 0 To 1
                n = Array(0#, 0#, 0#): n(axis) = 2 * side - 1
                boundary = labels(2 * axis + side)
                For i = 0 To nu - 1
                    For j = 0 To nv - 1
                        a = FacePoint(r, axis, side, axes, i / nu, j / nv)
                        b = FacePoint(r, axis, side, axes, (i + 1) / nu, j / nv)
                        c = FacePoint(r, axis, side, axes, (i + 1) / nu, (j + 1) / nv)
                        d = FacePoint(r, axis, side, axes, i / nu, (j + 1) / nv)
                        Triangle r, a, b, c, n, boundary: Triangle r, a, c, d, n, boundary
                    Next j
                Next i
            Next side
        Next axis
    Case "SPHERE"
        For i = 0 To nx - 1
            t = 2 * PI * i / nx
            For j = 0 To ny - 1
                ph = PI * j / ny
                a = SpherePoint(r, t, ph): b = SpherePoint(r, 2 * PI * ((i + 1) Mod nx) / nx, ph)
                c = SpherePoint(r, 2 * PI * ((i + 1) Mod nx) / nx, PI * (j + 1) / ny)
                d = SpherePoint(r, t, PI * (j + 1) / ny)
                If j > 0 Then Triangle r, a, b, c, Sub3(Mul3(Add3(Add3(a, b), c), 1 / 3), r.origin), "OUTER"
                If j < ny - 1 Then Triangle r, a, c, d, Sub3(Mul3(Add3(Add3(a, c), d), 1 / 3), r.origin), "OUTER"
            Next j
        Next i
    End Select
    ValidateTopology r
End Sub

Private Function FacePoint(ByVal r As CBemRegion, ByVal axis As Long, ByVal side As Long, ByVal axes As Variant, ByVal u As Double, ByVal v As Double) As Variant
    Dim p As Variant: p = Array(0#, 0#, 0#)
    p(axis) = r.Sizes(axis) * side: p(axes(0)) = r.Sizes(axes(0)) * u: p(axes(1)) = r.Sizes(axes(1)) * v
    FacePoint = Add3(r.origin, p)
End Function

Public Sub ValidateTopology(ByVal r As CBemRegion)
    Dim edges As Object, links As Object, seen As Object, starts As Object, adj As Object
    Dim e As Long, j As Long, a As Long, b As Long, mid As Long, p As Long, sign As Long
    Dim ids As Variant, q As Variant, uses As Variant, key As Variant, c As Variant, n As Variant, jac As Double
    Dim area As Double, areaScale As Double, compensation As Double, term As Double, volume As Double, queue As Collection, row As Collection, other As Variant
    Set edges = CreateObject("Scripting.Dictionary"): Set adj = CreateObject("Scripting.Dictionary")
    Set starts = CreateObject("Scripting.Dictionary")
    For e = 0 To r.elements.count - 1
        ids = r.elements(e + 1)
        n = r.Differential(e, IIf(r.dimension = 2, 0, 1 / 3), 1 / 3, jac)
        If r.dimension = 2 Then
            a = ids(0): b = ids(UBound(ids))
            If starts.Exists(CStr(a)) Then Fail r.RegionName & ": 輪郭が分岐しています。"
            starts.Add CStr(a), b
            q = Sub3(r.Vertices(a + 1), r.origin): c = Sub3(r.Vertices(b + 1), r.origin)
            term = q(0) * c(1) - q(1) * c(0)
            CompensatedAdd area, compensation, term: areaScale = areaScale + Abs(term)
        Else
            Set row = New Collection: adj.Add CStr(e), row
            q = r.Vertices(ids(0) + 1): c = r.Vertices(ids(1) + 1)
            volume = volume + Dot3(Sub3(q, r.origin), Cross3(Sub3(c, r.origin), Sub3(r.Vertices(ids(2) + 1), r.origin))) / 6
            For j = 0 To 2
                a = ids(j): b = ids((j + 1) Mod 3): mid = -1
                If r.ElementOrder = 2 Then mid = ids(3 + j)
                sign = 1: If a > b Then sign = -1
                key = CStr(MinLong(a, b)) & ":" & CStr(MaxLong(a, b))
                If edges.Exists(key) Then
                    uses = edges(key)
                    If uses(3) <> 1 Or uses(1) + sign <> 0 Or uses(2) <> mid Then Fail r.RegionName & ": 表面の共有辺が不整合です。"
                    adj(CStr(e)).Add uses(0): adj(CStr(uses(0))).Add e
                    edges(key) = Array(uses(0), uses(1), uses(2), 2)
                Else
                    edges.Add key, Array(e, sign, mid, 1)
                End If
            Next j
            'Check normals/Jacobians at corners and edge midpoints as well as centroid.
            For Each q In Array(Array(0#, 0#), Array(1#, 0#), Array(0#, 1#), Array(0.5, 0#), Array(0.5, 0.5), Array(0#, 0.5))
                c = r.Differential(e, CDbl(q(0)), CDbl(q(1)), jac)
                If Dot3(c, n) <= 0 Then Fail r.RegionName & ": 二次三角形が折れています。"
            Next q
        End If
    Next e
    Set seen = CreateObject("Scripting.Dictionary")
    If r.dimension = 2 Then
        ids = r.elements(1): p = ids(0)
        For e = 1 To r.elements.count
            If seen.Exists(CStr(p)) Or Not starts.Exists(CStr(p)) Then Fail r.RegionName & ": 単一の閉輪郭ではありません。"
            seen.Add CStr(p), True: p = starts(CStr(p))
        Next e
        If p <> ids(0) Or area <= 64 * 2.22044604925031E-16 * areaScale Then Fail r.RegionName & ": 反時計回りの非退化な閉輪郭が必要です。"
    Else
        For Each key In edges.keys
            uses = edges(key): If uses(3) <> 2 Then Fail r.RegionName & ": 表面が閉じていません。"
        Next key
        Set queue = New Collection: queue.Add 0: seen.Add "0", True
        Do While queue.count > 0
            p = queue(1): queue.Remove 1
            For Each other In adj(CStr(p))
                If Not seen.Exists(CStr(other)) Then seen.Add CStr(other), True: queue.Add other
            Next other
        Loop
        If seen.count <> r.elements.count Or volume <= 0 Then Fail r.RegionName & ": 単一の外向き閉表面が必要です。"
    End If
End Sub

Public Function MinLong(ByVal a As Long, ByVal b As Long) As Long
    If a < b Then MinLong = a Else MinLong = b
End Function
Public Function MaxLong(ByVal a As Long, ByVal b As Long) As Long
    If a > b Then MaxLong = a Else MaxLong = b
End Function
Public Function ElementMeasure(ByVal r As CBemRegion, ByVal e As Long) As Double
    Dim x As Variant, w As Variant, i As Long, jac As Double, n As Variant
    Dim a As Variant, b As Variant, c As Variant, ids As Variant
    If r.dimension = 2 Then
        x = Array(-0.906179845938664, -0.538469310105683, 0#, 0.538469310105683, 0.906179845938664)
        w = Array(0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189)
        For i = 0 To 4
            n = r.Differential(e, x(i), 0, jac): ElementMeasure = ElementMeasure + w(i) * jac
        Next i
    Else
        '7-point degree-5 Dunavant triangle rule; weights sum to 1/2.
        x = Array(Array(1 / 3, 1 / 3), Array(0.470142064105115, 0.470142064105115), Array(0.05971587178977, 0.470142064105115), Array(0.470142064105115, 0.05971587178977), Array(0.101286507323456, 0.101286507323456), Array(0.797426985353087, 0.101286507323456), Array(0.101286507323456, 0.797426985353087))
        w = Array(0.1125, 0.066197076394253, 0.066197076394253, 0.066197076394253, 0.062969590272414, 0.062969590272414, 0.062969590272414)
        For i = 0 To 6
            n = r.Differential(e, x(i)(0), x(i)(1), jac): ElementMeasure = ElementMeasure + w(i) * jac
        Next i
    End If
End Function
Public Function MaxEdge(ByVal r As CBemRegion, ByVal e As Long) As Double
    Dim ids As Variant, i As Long, j As Long, length As Double
    ids = r.elements(e + 1)
    If r.dimension = 2 Then
        MaxEdge = Norm3(Sub3(r.Vertices(ids(0) + 1), r.Vertices(ids(UBound(ids)) + 1)))
    Else
        For i = 0 To 2
            j = (i + 1) Mod 3: length = Norm3(Sub3(r.Vertices(ids(i) + 1), r.Vertices(ids(j) + 1)))
            If length > MaxEdge Then MaxEdge = length
        Next i
    End If
End Function

Private Function Cross2(ByVal a As Variant, ByVal b As Variant) As Double
    Cross2 = a(0) * b(1) - a(1) * b(0)
End Function
Public Function InsideRoundMesh(ByVal r As CBemRegion, ByVal point As Variant) As Boolean
    'Generated circle/sphere meshes are star-shaped about Origin. Find the ray's
    'triangle/line cone, then intersect the actual quadratic geometry by Newton.
    Dim delta As Variant, direction As Variant, distance As Double, ids As Variant, e As Long
    Dim a As Variant, b As Variant, c As Variant, u As Variant, v As Variant, w As Variant, n As Variant
    Dim da As Variant, db As Variant, residual As Variant, minusDir As Variant
    Dim t As Double, s As Double, aa As Double, bb As Double, det As Double, denom As Double
    Dim d00 As Double, d01 As Double, d11 As Double, d20 As Double, d21 As Double, stepA As Double, stepB As Double, stepT As Double
    Dim iteration As Long, tol As Double, coordTol As Double, candidate As Boolean
    delta = Sub3(point, r.origin): distance = Norm3(delta): tol = r.ModelScale * 0.000000001
    If distance <= tol Then InsideRoundMesh = True: Exit Function
    If distance >= r.radius Then Exit Function
    direction = Mul3(delta, 1 / distance): minusDir = Mul3(direction, -1): coordTol = 0.000000001
    For e = 0 To r.elements.count - 1
        ids = r.elements(e + 1): a = Sub3(r.Vertices(ids(0) + 1), r.origin): candidate = False
        If r.dimension = 2 Then
            b = Sub3(r.Vertices(ids(UBound(ids)) + 1), r.origin): u = Sub3(b, a)
            denom = Cross2(direction, u)
            If Abs(denom) > r.ModelScale * 0.000000000001 Then
                t = Cross2(a, u) / denom: aa = Cross2(a, direction) / denom
                candidate = t > 0 And aa >= -coordTol And aa <= 1 + coordTol
                s = 2 * aa - 1
            End If
        Else
            b = Sub3(r.Vertices(ids(1) + 1), r.origin): c = Sub3(r.Vertices(ids(2) + 1), r.origin)
            u = Sub3(b, a): v = Sub3(c, a): n = Cross3(u, v): denom = Dot3(n, direction)
            If denom > r.ModelScale ^ 2 * 0.00000000000001 Then
                t = Dot3(n, a) / denom: w = Sub3(Mul3(direction, t), a)
                d00 = Dot3(u, u): d01 = Dot3(u, v): d11 = Dot3(v, v): d20 = Dot3(w, u): d21 = Dot3(w, v)
                det = d00 * d11 - d01 * d01
                aa = (d11 * d20 - d01 * d21) / det: bb = (d00 * d21 - d01 * d20) / det
                candidate = t > 0 And aa >= -coordTol And bb >= -coordTol And aa + bb <= 1 + coordTol
            End If
        End If
        If candidate Then
            If r.ElementOrder = 2 Then
                For iteration = 1 To 12
                    If r.dimension = 2 Then
                        residual = Sub3(r.LocalPosition(e, s), Mul3(direction, t))
                        da = Mul3(Sub3(r.LocalPosition(e, s + 0.001), r.LocalPosition(e, s - 0.001)), 500)
                        det = Cross2(da, minusDir)
                        stepA = Cross2(residual, minusDir) / det: stepT = Cross2(da, residual) / det
                        s = s - stepA: t = t - stepT
                    Else
                        residual = Sub3(r.LocalPosition(e, aa, bb), Mul3(direction, t))
                        da = Mul3(Sub3(r.LocalPosition(e, aa + 0.001, bb), r.LocalPosition(e, aa - 0.001, bb)), 500)
                        db = Mul3(Sub3(r.LocalPosition(e, aa, bb + 0.001), r.LocalPosition(e, aa, bb - 0.001)), 500)
                        det = Dot3(da, Cross3(db, minusDir))
                        stepA = Dot3(residual, Cross3(db, minusDir)) / det
                        stepB = Dot3(da, Cross3(residual, minusDir)) / det
                        stepT = Dot3(da, Cross3(db, residual)) / det
                        aa = aa - stepA: bb = bb - stepB: t = t - stepT
                    End If
                    If Norm3(residual) < r.ModelScale * 0.00000000001 Then Exit For
                Next iteration
                If iteration > 12 Then Fail r.RegionName & ": 評価点の内部判定が収束しません。境界から離すかメッシュを細かくしてください。"
            End If
            InsideRoundMesh = distance < t - tol
            Exit Function
        End If
    Next e
End Function

'Refine a 2D region using the existing isoparametric map. Each child retains
'the exact parent geometry, including the quadratic representation of a circle.
Private Sub SplitMarked(ByVal r As CBemRegion, ByVal marks As Object)
    Dim tmp As New CBemRegion, names() As String, face As Variant, e As Variant, i As Long
    Dim parts As Long, k As Long, p As Variant, q As Variant, a As Double, b As Double
    tmp.origin = r.origin: tmp.ModelScale = r.ModelScale: tmp.ElementOrder = r.ElementOrder: tmp.dimension = 2
    ReDim names(0 To r.elements.count - 1)
    For Each face In r.groups.keys
        For Each e In r.groups(face): names(CLng(e)) = face: Next e
    Next face
    For i = 0 To r.elements.count - 1
        parts = IIf(marks.Exists(i), 2, 1)
        For k = 0 To parts - 1
            a = -1 + 2# * k / parts: b = -1 + 2# * (k + 1) / parts
            p = r.position(i, a): q = r.position(i, b)
            Segment tmp, p, q, names(i), r.position(i, (a + b) / 2)
        Next k
    Next i
    Set r.NodeLookup = tmp.NodeLookup: Set r.Vertices = tmp.Vertices
    Set r.elements = tmp.elements: Set r.groups = tmp.groups
End Sub

Public Function RefineLocal2D(ByVal cap As Long, ByVal uniform As Boolean) As Boolean
    Dim r As CBemRegion, marked As Object, marks As Object, name As Variant, point As Variant, e As Long
    Dim pair As Variant, leftMarks As Object, rightMarks As Object, leftIds As Collection, rightIds As Collection
    Dim mid As Variant, reach As Double, i As Long, a As Long, b As Long, count As Long, added As Long
    Set marked = CreateObject("Scripting.Dictionary")
    For Each name In Models.keys
        Set r = Models(name): Set marks = CreateObject("Scripting.Dictionary"): marked.Add CStr(name), marks
        count = count + r.elements.count
        For e = 0 To r.elements.count - 1
            If uniform Then
                marks.Add e, True
            Else
                mid = r.position(e, 0)
                reach = 0.85 * Norm3(Sub3(r.position(e, -1), r.position(e, 1)))
                For Each point In r.points
                    If Norm3(Sub3(mid, point)) < reach Then marks.Add e, True: Exit For
                Next point
            End If
        Next e
    Next name
    'The pairing stores opposite element IDs in matching order, even for reversed sides.
    For Each pair In InterfacePairs
        Set leftMarks = marked(pair(0)): Set rightMarks = marked(pair(2))
        Set leftIds = Models(pair(0)).groups(pair(1)): Set rightIds = pair(4)
        For i = 1 To leftIds.count
            a = leftIds(i): b = rightIds(i)
            If leftMarks.Exists(a) Or rightMarks.Exists(b) Then
                leftMarks(a) = True: rightMarks(b) = True
            End If
        Next i
    Next pair
    For Each name In Models.keys: added = added + marked(name).count: Next name
    If added = 0 Then Exit Function
    If count + added > cap Then Fail "局所細分化後の要素数 " & count + added & " が上限 " & cap & " を超えます。"
    For Each name In Models.keys
        Set r = Models(name): Set marks = marked(name)
        If marks.count > 0 Then SplitMarked r, marks
        r.InterfaceGroups.RemoveAll
    Next name
    RefineLocal2D = True
End Function

'Merge the ordered breakpoints of two straight, uniformly divided faces.
'The original matching checks still verify coordinates, geometry nodes and normals.
Private Function CommonFace(ByVal origin As Variant, ByVal finish As Variant, ByVal n As Long, ByVal m As Long) As Collection
    Dim points As New Collection, delta As Variant, i As Long, j As Long, a As Double, b As Double
    points.Add origin: delta = Sub3(finish, origin): i = 1: j = 1
    Do While i < n Or j < m
        a = CDbl(i) * m: b = CDbl(j) * n
        If a <= b Then
            points.Add Add3(origin, Mul3(delta, i / n))
        Else
            points.Add Add3(origin, Mul3(delta, j / m))
        End If
        If a <= b Then i = i + 1
        If b <= a Then j = j + 1
    Loop
    points.Add finish: Set CommonFace = points
End Function

Private Sub RepartitionFace(ByVal r As CBemRegion, ByVal face As String, ByVal nodes As Collection, ByVal reverse As Boolean)
    Dim tmp As New CBemRegion, name As Variant, e As Variant, j As Long, ids As Variant
    tmp.origin = r.origin: tmp.ModelScale = r.ModelScale: tmp.ElementOrder = r.ElementOrder: tmp.dimension = 2
    For Each name In r.groups.keys
        If CStr(name) = face Then
            If reverse Then
                For j = nodes.count To 2 Step -1: Segment tmp, nodes(j), nodes(j - 1), face: Next j
            Else
                For j = 1 To nodes.count - 1: Segment tmp, nodes(j), nodes(j + 1), face: Next j
            End If
        Else
            For Each e In r.groups(name)
                ids = r.elements(CLng(e) + 1)
                Segment tmp, r.Vertices(ids(0) + 1), r.Vertices(ids(UBound(ids)) + 1), CStr(name)
            Next e
        End If
    Next name
    Set r.NodeLookup = tmp.NodeLookup: Set r.Vertices = tmp.Vertices
    Set r.elements = tmp.elements: Set r.groups = tmp.groups
End Sub

Public Sub AlignBondedFaces(ByVal cap As Long)
    Dim s As Worksheet, row As Long, a As CBemRegion, b As CBemRegion, na As String, nb As String
    Dim leftFace As Collection, rightFace As Collection, key As Variant, total As Long, nodes As Collection, seen As Object
    Dim p As Variant, q As Variant, u As Variant, v As Variant, tol As Double
    Set s = WS("接合"): Set seen = CreateObject("Scripting.Dictionary")
    For Each key In Models.keys: total = total + Models(key).elements.count: Next key
    For row = FIRST_ROW To LastRow(s, 4)
        If ActiveRow(s, row, 4) Then
            If Not Models.Exists(TextAt(s, row, 1)) Or Not Models.Exists(TextAt(s, row, 3)) Then Fail "接合する領域 ID を確認してください。"
            Set a = Models(TextAt(s, row, 1)): Set b = Models(TextAt(s, row, 3))
            na = UCase$(TextAt(s, row, 2)): nb = UCase$(TextAt(s, row, 4))
            If a Is b Then Fail "接合は異なる2領域を指定してください。"
            If Not a.groups.Exists(na) Or Not b.groups.Exists(nb) Then Fail "接合する境界名を確認してください。"
            If seen.Exists(a.RegionName & "/" & na) Or seen.Exists(b.RegionName & "/" & nb) Then Fail "接合境界が重複しています。"
            seen.Add a.RegionName & "/" & na, True: seen.Add b.RegionName & "/" & nb, True
            Set leftFace = a.groups(na): Set rightFace = b.groups(nb)
            If leftFace.count <> rightFace.count Then
                If a.dimension <> 2 Or a.ShapeName = "CIRCLE" Or b.ShapeName = "CIRCLE" Then Fail "分割数の自動整合は2Dの直線辺のみです。"
                p = a.position(leftFace(1), -1): q = a.position(leftFace(leftFace.count), 1)
                u = b.position(rightFace(1), -1): v = b.position(rightFace(rightFace.count), 1)
                tol = MaxDouble(a.ModelScale, b.ModelScale) * 0.00000000001
                If Norm3(Sub3(p, v)) > tol Or Norm3(Sub3(q, u)) > tol Then Fail "分割数の自動整合には両端が一致し、向きが逆の直線辺が必要です。"
                Set nodes = CommonFace(p, q, leftFace.count, rightFace.count)
                total = total + 2 * (nodes.count - 1) - leftFace.count - rightFace.count
                If total > cap Then Fail "接合の自動整合後の要素数が上限を超えます。"
                RepartitionFace a, na, nodes, False: RepartitionFace b, nb, nodes, True
                LogAction "接合の自動整合", "OK", a.RegionName & "/" & na & " + " & b.RegionName & "/" & nb & " → " & nodes.count - 1 & " 分割"
            End If
        End If
    Next row
End Sub

