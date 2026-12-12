"""Exercise the native boundary editor, transects and fixed plot settings."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from native_checks import session
from verify_fmm import good, run
from verify_regression import reset


def main():
    with TemporaryDirectory() as folder, session("sections_regression.json") as (app, book, passed):
        mesh, bc, section, view = (book.Worksheets(name) for name in
                                   ("メッシュ表示", "境界条件", "断面比較", "分布図"))
        op = reset(app, book)
        mesh.Range("R16").Value2 = .7
        good(app, book, "API_Generate", True)
        chart = mesh.ChartObjects(1).Chart
        assert chart.SeriesCollection().Count == 5 and chart.Shapes.Count == 4
        assert {r[0] for r in mesh.Range("Q21:Q24").Value2} == {"LEFT", "RIGHT", "BOTTOM", "TOP"}
        select = {chart.SeriesCollection(i).Name.split("/")[-1]: i for i in range(1, 5)}
        assert mesh.Shapes("Pick_2_0").OnAction == "BEM_SelectMesh"
        assert mesh.Shapes("Pick_2_1").AlternativeText == "block/RIGHT"
        good(app, book, "API_SelectMeshButton", "Pick_2_0")
        assert mesh.Range("Q8").Value2 == 100 and mesh.Range("Q5").Value2 == "RIGHT"
        good(app, book, "API_Section")
        assert section.ChartObjects(1).Chart.SeriesCollection().Count == 1
        np.testing.assert_allclose(section.Range("F26:F46").Value2, 100, atol=.015)
        good(app, book, "API_KeepSection")
        assert section.Range("A26").Value2 is None
        section.Range("E4").Value2 = "ケース 2"
        mesh.Range("Q8").Value2 = 130
        good(app, book, "API_ApplySelection")
        assert bc.Range("D9").Value2 == 130 and "旧入力" in op.Range("B22").Value2
        good(app, book, "API_Section")
        assert section.ChartObjects(1).Chart.SeriesCollection().Count == 2
        np.testing.assert_allclose(section.Range("H26:H46").Value2, 30, atol=.015)
        pdf = Path(folder) / "断面比較.pdf"
        good(app, book, "API_SectionPDF", str(pdf))
        assert pdf.read_bytes().startswith(b"%PDF") and pdf.stat().st_size > 5000
        assert run(app, book, "API_SectionPDF", str(pdf)).startswith("ERROR:")
        passed("load selection, support symbols, water reference and compared stress section",
               change_kPa=30, samples=21, curves=2)

        section.Range("B6").Value2 = -.1
        assert section.ChartObjects().Count == 0
        assert run(app, book, "API_KeepSection").startswith("ERROR:")
        assert "比較を省略" in good(app, book, "API_Section")
        assert section.Range("F26").Value2 is None and section.Range("I26").Value2 == "領域外"
        assert section.Range("H46").Value2 is None
        section.Range("B6").Value2 = .1
        section.Range("C4").Value2 = "最大せん断"
        good(app, book, "API_Section")
        np.testing.assert_allclose(section.Range("F36").Value2, 65, atol=.015)
        section.Range("D4").Value2 = 202
        assert "201" in run(app, book, "API_Section")
        assert section.Range("A26").Value2 is None
        passed("section gaps, changed coordinates, different quantity, point limit and stale export")

        good(app, book, "API_SelectBoundary", select["TOP"])
        mesh.Range("P8").Value2 = "p"
        mesh.Range("Q8").Value2 = 45
        mesh.Range("R8").Value2 = 5
        mesh.Range("Q11").Value2 = "X"
        good(app, book, "API_ApplySelection")
        assert bc.Range("B6").Value2 == "ALL" and bc.Range("B10").Value2 == "TOP"
        assert bc.Range("I10:J10").Value2[0] == ("X", 5)
        good(app, book, "API_SelectBoundary", select["LEFT"])
        mesh.Range("P8").Value2 = "t"
        before = bc.Range("A6:L10").Value2
        assert "取り消し" in run(app, book, "API_ApplySelection")
        assert before == bc.Range("A6:L10").Value2 and app.EnableEvents
        good(app, book, "API_SelectMeshButton", "Pick_2_1")
        bc.Range("D9").Value2 = 90
        assert run(app, book, "API_ApplySelection").startswith("ERROR:")
        assert bc.Range("D9").Value2 == 90
        passed("individual ramp over ALL, rigid mode rollback and stale selection rejection")

        reset(app, book)
        view.Range("F31").Value2 = 0
        view.Range("O31").Value2 = 150
        view.Range("X31").Value2 = 20
        view.Range("Z4").Value2 = 6
        view.Range("P4").Value2 = "von Mises"
        good(app, book, "API_PlotFields")
        assert "下限" in view.Range("B27").Value2 and "2.00E+01" in view.Range("V26").Value2
        np.testing.assert_allclose(view.Range("BB8:BC43").Value2,
                                   np.tile([np.sqrt(7900), 50], (36, 1)), atol=.08)
        view.Range("F31").Value2 = 155
        assert view.Range("BB8").Value2 is None
        assert "上限" in run(app, book, "API_PlotFields")
        view.Range("F31").Value2 = 0
        view.Range("X31").Value2 = 10000
        assert "倍率" in run(app, book, "API_PlotFields")
        passed("fixed limits and displacement scale, equivalent stress and maximum shear")

        op = reset(app, book, "3D_BOX", div=1)
        op.Range("B7").Value2 = 0
        mesh.Range("Q15").Value2 = 0
        mesh.Range("S15").Value2 = 0
        good(app, book, "API_Generate", True)
        assert mesh.ChartObjects(1).Chart.SeriesCollection().Count >= 5
        assert len(set(r[0] for r in mesh.Range("Q21:Q26").Value2)) == 6
        x0 = np.array([a for a, in mesh.Range("T1:T54").Value2[::3] if a is not None])
        np.testing.assert_allclose([x0.min(), x0.max()], [0, 1], atol=1e-14)
        mesh.Range("S15").Value2 = 100
        assert "仰角" in run(app, book, "API_Generate", True)
        mesh.Range("S15").Value2 = 35
        view.Range("X31:AB31").ClearContents()
        view.Range("AH31").Value2 = 1.1
        assert "断面 Z" in run(app, book, "API_PlotFields")
        view.Range("AH31").Value2 = .4
        good(app, book, "API_PlotFields")
        np.testing.assert_allclose(view.Range("AQ8:AQ43").Value2, .4)
        passed("3D orientation and user-defined horizontal stress slice", z_m=.4)


if __name__ == "__main__":
    main()
