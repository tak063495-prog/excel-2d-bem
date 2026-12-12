    Case "EXSSAS安全率"
        If Not Intersect(Target, Sh.Range("C5:C15,D10,D13,D15,F5:I24")) Is Nothing Then BEMEXSSASChanged
    Case "解析ツール"
        If Not Intersect(Target, Sh.Range("E4:M7")) Is Nothing Then AdvancedChanged
