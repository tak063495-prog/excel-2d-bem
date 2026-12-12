"""Native contour import, common refinement and Excel-to-Darcy regressions."""
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import win32com.client
from verify_fmm import BOOK, OUT, good, run
from verify_regression import reset
from elasticbem.model import build, solve_model
from elasticbem.seepage import couple_seepage
from threadpoolctl import threadpool_limits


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
        app.EnableEvents = True
        contour = book.Worksheets("輪郭2D")
        domain = book.Worksheets("領域")
        points = book.Worksheets("評価点")
        op = reset(app, book, "2D_POLYGON", 2)
        assert contour.Shapes("Go_BEM_ImportContour").OnAction == "BEM_ImportContour"
        contour.Range("A15:D15").Value2 = (("other", 1, 9., 1.),)
        with TemporaryDirectory() as tmp:
            csv = Path(tmp) / "outline.csv"
            csv.write_text("x_m,y_m\n0,0\n2,0\n2,1\n1,1\n1,2\n0,2\n0,0\n", encoding="utf-8-sig")
            status = good(app, book, "API_ImportContour", str(csv), "block")
            assert "6 頂点" in status and contour.Range("A15").Value2 == "other"
            assert contour.Range("B16").Value2 == 6
            assert good(app, book, "API_Solve").startswith("OK:")
            poly = json.loads(good(app, book, "ModelJSON"))
            build(poly)
            assert len(poly["regions"][0]["elements"]) == 12
            passed("closed concave CSV replaces only its POLYGON and solves", vertices=6)
            original = contour.Range("A6:D16").Value2
            for payload in ("x_m,y_m\n0,0\n1,1\n0,1\n1,0", "x,y\n0,0\n0,0\n1,1",
                            "x,y\n1,1\n=7,4\n0,3", "x,z\n1,2\n0,1\n0,0"):
                csv.write_text(payload, encoding="utf-8")
                assert run(app, book, "API_ImportContour", str(csv), "block").startswith("ERROR:")
                assert app.EnableEvents and contour.Range("A6:D16").Value2 == original
            assert "収束OK" in op.Range("B22").Value2
            passed("invalid contour leaves every row and current solution unchanged", cases=4)

        op = reset(app, book, "2D_JOIN", 4)
        op.Range("B13").Value2 = "dense"
        domain.Range("L6").Value2 = 3
        assert "要素数" in run(app, book, "API_Generate", False)
        op.Range("B65").Value2 = 1
        status = good(app, book, "API_Solve")
        assert status.startswith("OK:") and op.Range("B19").Value2 == 35, status
        model = json.loads(good(app, book, "ModelJSON"))
        iface = model["interfaces"][0]
        assert len(iface["elements_a"]) == len(iface["elements_b"]) == 6
        with threadpool_limits(limits=1):
            regions, uu, tt, linear = solve_model(model)
        assert linear["converged"] and linear["interface_displacement_jump_max"] < 1e-10
        records = np.array(book.Worksheets("境界結果").Range("H6:M110").Value2, dtype=float)
        np.testing.assert_allclose(records[:, :2], np.concatenate(uu), rtol=5e-6, atol=1e-9)
        np.testing.assert_allclose(records[:, 3:5], np.concatenate(tt), rtol=5e-6, atol=3e-5)
        passed("3-to-4 interface merged into six exact segments versus Python", dof=210)

        hydraulic = dict(materials={name: dict(conductivity_m_s=k, gamma_total_kN_m3=20.)
                                     for name, k in [("left", 2e-5), ("right", 1e-5)]},
                         gamma_water_kN_m3=10., max_area_m2=.5,
                         prescribed_heads=[dict(segment=[[0, 0], [0, 1]], head=2.),
                                           dict(segment=[[2, 0], [2, 1]], head=1.)])
        coupled, flow = couple_seepage(model, hydraulic)
        with threadpool_limits(limits=1):
            _, _, _, report = solve_model(coupled)
        assert report["converged"] and report["interface_traction_imbalance_max"] < 1e-8
        np.testing.assert_allclose(flow["balance"]["inflow_m2_s"], 2e-5/3, atol=1e-12)
        passed("Excel common interface to two-layer hydraulic and mechanical solution",
               discharge_m2_s=flow["balance"]["inflow_m2_s"], residual=report["true_relative_residual"])
        op.Range("B63").Value2 = 1
        points.Range("C6:D6").Value2 = ((.98, .5),)
        assert good(app, book, "API_Solve").startswith("OK:")
        refined = json.loads(good(app, book, "ModelJSON"))
        build(refined)
        assert len(refined["interfaces"][0]["elements_a"]) > 6
        passed("local refinement after interface alignment remains conforming")
        op.Range("B63").Value2 = 0
        op.Range("B9").Value2 = 34
        assert "上限" in run(app, book, "API_Generate", False)
        op.Range("B9").Value2 = 20000
        domain.Range("D7").Value2 = 1.01
        assert "両端" in run(app, book, "API_Generate", False)
        assert app.EnableEvents
        passed("mismatched endpoints and post-alignment element budget rejected")
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()
    (OUT / "geometry_regression.json").write_text(
        json.dumps(dict(verified_on=date.today().isoformat(), all_passed=True, tests=results),
                   ensure_ascii=False, indent=2), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
