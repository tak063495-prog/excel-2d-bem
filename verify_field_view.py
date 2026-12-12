"""Regression for the native dashboard, live BEM stress maps and model invalidation."""
from datetime import date
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import numpy as np
import win32com.client
from verify_fmm import BOOK, OUT, good, run
from verify_regression import reset


def check_buttons(sheet, expected):
    shapes = list(sheet.Shapes)
    assert {s.OnAction for s in shapes} == set(expected) and len(shapes) == len(expected)
    for a, b in combinations(shapes, 2):
        assert (a.Left + a.Width <= b.Left or b.Left + b.Width <= a.Left
                or a.Top + a.Height <= b.Top or b.Top + b.Height <= a.Top), (a.Name, b.Name)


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
        app.EnableEvents = True
        home, view, op = (book.Worksheets(name) for name in ("ホーム", "分布図", "操作"))
        basic = ["BEM_Check", "BEM_Generate", "BEM_Solve", "BEM_Sample2D", "BEM_Sample3D",
                 "BEM_Import", "BEM_Export"]
        assert book.ActiveSheet.Name == "ホーム"
        check_buttons(home, basic + ["BEM_PlotFields", "BEM_CompareAccuracy"])
        check_buttons(op, basic + ["BEM_Preview"])
        assert home.Hyperlinks.Count == 14
        for link in home.Hyperlinks:
            assert not link.Address and book.Worksheets(link.SubAddress.split("!")[0].strip("'")).Visible
        assert "384 DOF" in home.Range("E5").Value2 and "未確認" in home.Range("H6").Value2
        assert "有効 81" in view.Range("B5").Value2 and view.Shapes.Count > 160
        passed("home links, non-overlapping controls and saved field plot", links=14, buttons=17)
        model_points = book.Worksheets("評価点")
        base = model_points.Range("A6:E7").Value2
        status = good(app, book, "API_PlotFields")
        assert model_points.Range("A6:E7").Value2 == base
        data = view.Range("AO8:BA88").Value2
        assert all(r[-1] == "OK" for r in data)
        np.testing.assert_allclose(data[40][:3], [.5, .5, 0], atol=1e-12)
        np.testing.assert_allclose(data[40][5:11], [100, 0, 0, 100, 0, 0], atol=.001)
        np.testing.assert_allclose(data[40][3:5], [.00151666667, -.00065], atol=1e-8)
        with TemporaryDirectory() as tmp:
            good(app, book, "API_Export", tmp)
            report = json.loads((Path(tmp) / "report.json").read_text(encoding="utf-8-sig"))
            checks = report["regions"][0]["interior_reports"]
            assert len(checks) == 1 and checks[0]["point_id"] == "P1"
        passed("81 actual field samples leave original result and report intact", center=data[40])
        view.Range("P4").Value2 = "面内変位量"
        assert view.Shapes.Count == 1 and view.Range("AO8").Value2 is None
        view.Range("Z4").Value2 = 6
        good(app, book, "API_PlotFields")
        assert view.Range("B8").Interior.Color != view.Range("S25").Interior.Color
        assert view.Range("AO44").Value2 is None
        view.Range("F4").Value2 = "does_not_exist"
        assert "領域 ID" in run(app, book, "API_PlotFields")
        assert view.Shapes.Count == 1 and app.EnableEvents
        view.Range("F4").Value2 = "自動"
        view.Range("Z4").Value2 = 16
        assert "分割数" in run(app, book, "API_PlotFields")
        view.Range("Z4").Value2 = 6
        passed("component switch, invalid region and unsupported grid clear stale graphics")

        reset(app, book, div=6)
        assert "DOF" not in home.Range("E5").Value2
        book.Worksheets("境界条件").Range("D9:F9").Value2 = ((-67, "t", 23),)
        view.Range("P4").Value2 = "σ2"
        good(app, book, "API_Generate", False)
        good(app, book, "API_Solve")
        good(app, book, "API_PlotFields")
        rows = view.Range("AO8:BA43").Value2
        for row in rows:
            assert row[-1] == "OK"
            matrix = np.array([[row[5], row[7]], [row[7], row[6]]])
            eig, vectors = np.linalg.eigh(matrix)
            np.testing.assert_allclose(row[8:10], eig[::-1], atol=1e-9)
            angle = np.deg2rad(row[10])
            assert abs(np.dot(vectors[:, 1], [np.cos(angle), np.sin(angle)])) > 1 - 1e-10
        passed("principal stresses and directions against NumPy under shear", points=len(rows))

        op = reset(app, book, "2D_CIRCLE", 12)
        assert view.Shapes.Count == 1 and view.Range("BA8").Value2 is None
        good(app, book, "API_PlotFields")
        data = view.Range("AO8:BA43").Value2
        assert data[0][-1] == "領域外" and data[0][8] is None
        assert data[14][-1] == "OK" and data[14][10] is None and data[14][11] == 0
        assert view.Range("B8").Interior.Color == 0xffffff
        passed("outside mask and undefined principal directions on unloaded circle")

        op = reset(app, book, "2D_JOIN", 4)
        view.Range("F4").Value2 = "right"
        good(app, book, "API_PlotFields")
        assert min(x[0] for x in view.Range("AO8:AO43").Value2) > 1
        passed("chosen material region in joined model")
        op = reset(app, book, "3D_BOX", 1)
        op.Range("B7").Value2 = 0
        view.Range("F4").Value2 = "自動"
        view.Range("P4").Value2 = "σxx"
        status = good(app, book, "API_PlotFields")
        assert "Z =" in status and app.EnableEvents
        np.testing.assert_allclose(np.asarray(view.Range("AQ8:AQ43").Value2, float), .5)
        assert any(x[0] == "OK" for x in view.Range("BA8:BA43").Value2)
        passed("3D horizontal mid-plane field and projected displacement", status_text=status)
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()
    (OUT / "field_view_regression.json").write_text(
        json.dumps(dict(verified_on=date.today().isoformat(), all_passed=True, tests=results),
                   ensure_ascii=False, indent=2), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
