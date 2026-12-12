"""Excel-only accuracy audit regression. The delivery workbook stays read-only."""
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import win32com.client
from verify_fmm import BOOK, OUT, good, run
from verify_regression import reset

# A constant unit traction on a unit square integrates to 4 kN/m;
# a tangential traction about the centre has zero resultant and nonzero torque.
PROBE = """
Public Function QA_Balance(ByVal mode As Long) As String
    Dim sr As CSolveRegion, forces() As Double, old() As Double, i As Long
    Set sr = SolveData("block"): old = sr.T: ReDim forces(1 To sr.ND)
    For i = 1 To sr.NF
        If mode = 1 Then
            forces(2 * i - 1) = 1
        ElseIf mode = 2 Then
            forces(2 * i - 1) = 0.5 - sr.WorldCoordinate(i, 2)
            forces(2 * i) = sr.WorldCoordinate(i, 1) - 0.5
        End If
    Next i
    sr.T = forces: MeasureEquilibrium sr
    QA_Balance = "{""resultant"":" & sr.ForceJSON & ",""balance"":" & sr.BalanceJSON & "}"
    sr.T = old: MeasureEquilibrium sr
End Function
"""


def main():
    results = []

    def passed(test, **detail):
        results.append(dict(test=test, status="PASS", detail=detail))
        print("PASS", test, detail, flush=True)

    win32com.client.gencache.GetClassForCLSID = lambda _: None
    app = win32com.client.DispatchEx("Excel.Application")
    app.Visible = app.DisplayAlerts = app.EnableEvents = False
    app.AutomationSecurity = 1
    book = None
    try:
        book = app.Workbooks.Open(str(BOOK), 0, True)
        book.VBProject.VBComponents.Add(1).CodeModule.AddFromString(PROBE)
        app.EnableEvents = True
        audit = book.Worksheets("精度確認")
        interior = book.Worksheets("内点結果")

        def solve_and_compare():
            status = good(app, book, "API_Solve")
            assert status.startswith("OK:"), status
            before = interior.Range("A6:Q7").Value2
            data = json.loads(good(app, book, "API_CompareAccuracy"))
            assert app.EnableEvents and before == interior.Range("A6:Q7").Value2
            with TemporaryDirectory() as tmp:
                good(app, book, "API_Export", tmp)
                report = json.loads((Path(tmp) / "report.json").read_text(encoding="utf-8-sig"))
                assert report["accuracy_checks"] == data
                assert report["linear_solver"]["DOF"] == book.Worksheets("操作").Range("B21").Value2
                assert "moment_xyz" in report["regions"][0]["equilibrium"]
            return data

        op = reset(app, book, div=16)
        op.Range("B49").Value2 = 2
        low = solve_and_compare()
        sigma = interior.Range("I6").Value2
        assert 101 < sigma < 102 and low["fmm"]["status"] == "review", (sigma, low)
        assert low["fmm"]["max_ds_kPa"] > 1 and low["mesh"]["dof"] == 768
        assert audit.Range("C8").Value2 == "要確認" and op.Range("B49").Value2 == 2
        passed("low FMM order flagged despite small residual", sxx_kPa=sigma, **low)
        op.Range("B49").Value2 = 6
        assert audit.Range("C8").Value2 == "未確認"
        high = solve_and_compare()
        assert abs(interior.Range("I6").Value2 - 100) < 0.001
        assert high["balance_passed"] and high["fmm"]["status"] == "within_tolerance", high
        assert high["mesh"]["status"] == "within_tolerance", high
        passed("high-order FMM and doubled mesh", **high)

        force, torque, zero = [json.loads(good(app, book, "QA_Balance", i)) for i in (1, 2, 0)]
        assert abs(force["resultant"][0] - 4) < 1e-10 and force["balance"]["force_ratio"] > .99
        assert torque["balance"]["force_ratio"] < 1e-10
        assert abs(torque["balance"]["moment_xyz"][2] - 4/3) < 1e-10
        assert torque["balance"]["moment_ratio"] > 0.01
        assert zero["balance"]["moment_ratio"] == zero["balance"]["force_ratio"] == 0
        passed("independent force, pure moment and zero load integrals", force=force, torque=torque)

        op = reset(app, book)
        op.Range("B13").Value2 = "dense"
        book.Worksheets("領域").Range("D6:E6").Value2 = ((17.25, -23.5),)
        book.Worksheets("評価点").Range("C6:D6").Value2 = ((17.75, -23),)
        dense = solve_and_compare()
        assert dense["balance_passed"] and dense["fmm"]["status"] == "not_applicable"
        assert dense["mesh"]["status"] == "within_tolerance", dense
        passed("translated dense square equilibrium", **dense)
        op.Range("B9").Value2 = 16
        limited = solve_and_compare()
        assert limited["mesh"]["status"] == "unresolved" and audit.Range("C9").Value2 == "未確認"
        assert op.Range("B21").Value2 == 96
        passed("failed refinement preserves exportable base solution", **limited)
        book.Worksheets("評価点").Range("A6:E20").ClearContents()
        assert "評価点" in run(app, book, "API_CompareAccuracy")
        assert app.EnableEvents and audit.Range("C9").Value2 == "未確認"
        passed("absent interior points cannot pass a sensitivity test")
        op = reset(app, book, "3D_BOX", 1)
        op.Range("B13").Value2 = "dense"
        box = solve_and_compare()
        assert box["balance_passed"] and box["mesh"]["dof"] == 864, box
        passed("3D box mesh comparison and balance", **box)
        op = reset(app, book)
        op.Range("B49").Value2 = 8
        maximum = solve_and_compare()
        assert maximum["fmm"]["status"] == "order_limit" and audit.Range("C8").Value2 == "未確認"
        passed("maximum order does not silently pass", **maximum)
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()

    (OUT / "accuracy_regression.json").write_text(
        json.dumps(dict(verified_on=date.today().isoformat(), all_passed=True, tests=results),
                   ensure_ascii=False, indent=2), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
