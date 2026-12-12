"""Desktop Excel integration checks for adaptive bisection and operator caching."""
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import win32com.client
from verify_fmm import BOOK, QA, OUT, good, run
from verify_regression import reset
from elasticbem.model import build
from elasticbem.operators import FMM

PROBE = """
Public Function QA_Reused() As Boolean
    QA_Reused = ReusedOperators
End Function
"""


def main():
    results = []

    def passed(test, **detail):
        print("PASS", test, detail, flush=True)
        results.append(dict(test=test, status="PASS", detail=detail))

    win32com.client.gencache.GetClassForCLSID = lambda _: None
    app = win32com.client.DispatchEx("Excel.Application")
    app.Visible = app.DisplayAlerts = app.EnableEvents = False
    app.AutomationSecurity = 1
    book = None
    try:
        book = app.Workbooks.Open(str(BOOK), 0, True)
        comp = book.VBProject.VBComponents.Add(1)
        comp.Name = "QA_Fmm"
        comp.CodeModule.AddFromString((QA/"QA_Fmm.vba").read_text(encoding="utf-8") + PROBE)
        app.EnableEvents = True
        op = book.Worksheets("操作")
        bc = book.Worksheets("境界条件")
        points = book.Worksheets("評価点")
        interior = book.Worksheets("内点結果")

        def solve(reused):
            start = perf_counter()
            status = good(app, book, "API_Solve")
            elapsed = perf_counter() - start
            assert status.startswith("OK:"), status
            assert run(app, book, "QA_Reused") == reused, (status, op.Range("D34").Value2)
            assert ("演算子再利用" in op.Range("D34").Value2) == reused
            return elapsed

        def boundary():
            count = int(op.Range("B20").Value2)
            return np.array(book.Worksheets("境界結果").Range(f"H6:M{5 + count}").Value2, dtype=float)

        def model():
            return json.loads(good(app, book, "ModelJSON"))

        reset(app, book, div=16)
        cold = solve(False)
        first = boundary()
        bc.Range("D9").Value2 = -65
        warm = solve(True)
        np.testing.assert_allclose(boundary(), -.65 * first, rtol=2e-7, atol=2e-7)
        np.testing.assert_allclose(interior.Range("I6").Value2, -65, atol=.001)
        with TemporaryDirectory() as tmp:
            good(app, book, "API_Export", tmp)
            report = json.loads((Path(tmp)/"report.json").read_text(encoding="utf-8-sig"))
            assert report["linear_solver"]["operators_reused"]
        reused_result = boundary()
        op.Range("B64").Value2 = 0
        forced = solve(False)
        np.testing.assert_allclose(boundary(), reused_result, rtol=1e-11, atol=1e-11)
        passed("FMM reuse agrees with independent rebuild after load reversal",
               first_s=cold, reused_s=warm, rebuilt_s=forced)

        op.Range("B64").Value2 = 1
        op.Range("B49").Value2 = 4
        solve(False)
        bc.Range("C9:D9").Value2 = (("u", .002),)
        solve(False)
        bc.Range("D9").Value2 = .003
        solve(True)
        book.Worksheets("材料").Range("B6").Value2 = 40000
        solve(False)
        book.Worksheets("領域").Range("K6:L6").Value2 = ((4, 4),)
        solve(False)
        passed("operator cache excludes changed order, BC type, material or mesh")

        reset(app, book, div=4)
        op.Range("B13").Value2 = "dense"
        op.Range("B63").Value2 = 2
        points.Range("C6:D6").Value2 = ((.02, .5),)
        solve(False)
        base = model()
        n = len(base["regions"][0]["elements"])
        assert n == 20, n
        build(base)
        np.testing.assert_allclose(interior.Range("I6").Value2, 100, atol=.001)
        checks = json.loads(good(app, book, "API_CompareAccuracy"))
        assert checks["mesh"]["dof"] == 2 * n * 6, checks
        assert model() == base
        bc.Range("D9").Value2 = 55
        solve(True)
        np.testing.assert_allclose(interior.Range("I6").Value2, 55, atol=.001)
        passed("near-point bisection, nested comparison and dense reuse", before=16, after=n)
        op.Range("B9").Value2 = n - 1
        assert "上限" in run(app, book, "API_Generate", False)
        op.Range("B9").Value2 = 20000
        solve(False)
        op.Range("B63").Value2 = 5
        assert "B63" in run(app, book, "API_Generate", False)
        passed("element budget and unsupported depth rejected, retry valid")

        reset(app, book, "2D_JOIN", 4)
        points.Range("C6:D6").Value2 = ((.98, .5),)
        op.Range("B63").Value2 = 2
        solve(False)
        joined = model()
        build(joined)
        iface = joined["interfaces"][0]
        assert len(iface["elements_a"]) == len(iface["elements_b"]) == 8
        assert [len(r["elements"]) for r in joined["regions"]] == [20, 20]
        passed("opposite interface elements split in lockstep", pairs=8)

        reset(app, book, "2D_CIRCLE", 12)
        op.Range("B63").Value2 = 2
        points.Range("C6:D6").Value2 = ((.48, 0),)
        good(app, book, "API_Generate", False)
        circle = model()
        build(circle)
        n = len(circle["regions"][0]["elements"])
        assert 12 < n < 48
        passed("quadratic circle stays closed after local refinement", elements=n)
        op = reset(app, book, "3D_BOX", 1)
        op.Range("B63").Value2 = 1
        assert "2D" in run(app, book, "API_Generate", False)
        op.Range("B63").Value2 = 0
        op.Range("B7").Value2 = 0
        op.Range("B49").Value2 = 2
        book.Worksheets("領域").Range("K6:M6").Value2 = ((4, 4, 4),)
        op.Range("B50").Value2 = 8
        op.Range("B51").Value2 = .9
        points.Range("A6:E10").ClearContents()
        solve(False)
        m = model()
        regions = build(m)[0]
        r = regions[0]
        assert json.loads(run(app, book, "QA_State"))["regions"][0]["operator"]["far_pairs"] > 0
        fmm = FMM(r["mesh"], r["mat"], p=2, leaf=8, theta=.9, cache_mb=128)
        ids = np.arange(len(r["mesh"].x)*3)
        ref = fmm.apply(np.cos(ids*.29+1.2).reshape(-1, 3), (.001*np.sin(ids*.37+1.2)).reshape(-1, 3))
        actual = np.asarray(run(app, book, "QA_Apply", "block", 1.2), float).ravel()
        np.testing.assert_allclose(actual, ref.ravel(), rtol=1e-8, atol=1e-10)
        passed("3D FMM far and near product versus Python", dof=len(ids))
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()
    (OUT / "refinement_regression.json").write_text(
        json.dumps(dict(verified_on=date.today().isoformat(), all_passed=True, tests=results),
                   ensure_ascii=False, indent=2), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
