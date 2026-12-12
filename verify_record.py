"""Preserve review warnings through export, import, PDF and Excel snapshots."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from native_checks import session
from verify_fmm import good, run
from verify_regression import reset


def main():
    with TemporaryDirectory() as folder, session("record_regression.json") as (app, book, passed):
        op = reset(app, book, div=16)
        op.Range("B49").Value2 = 2
        audit = book.Worksheets("精度確認")
        good(app, book, "API_Solve")
        good(app, book, "API_CompareAccuracy")
        before = audit.Range("C5:E9").Value2
        good(app, book, "API_Export", folder)
        path = Path(folder)
        report = path / "report.json"
        data = json.loads(report.read_text(encoding="utf-8-sig"))
        assert not data["all_requested_checks_passed"] and data["solver_checks_passed"]
        assert data["accuracy_status"] == "review"
        good(app, book, "API_Import", folder)
        assert "要確認" in op.Range("B22").Value2 and audit.Range("C5:E9").Value2 == before
        assert "要確認" in book.Worksheets("ホーム").Range("H6").Value2
        passed("sensitivity warnings and numerical differences survive reimport")
        del data["solver_checks_passed"], data["accuracy_status"]
        data["all_requested_checks_passed"] = True
        report.write_text(json.dumps(data), encoding="utf-8")
        good(app, book, "API_Import", folder)
        assert "要確認" in op.Range("B22").Value2 and audit.Range("C8").Value2 == "要確認"
        data["accuracy_checks"]["mesh"]["status"] = "invalid"
        report.write_text(json.dumps(data), encoding="utf-8")
        assert run(app, book, "API_Import", folder).startswith("ERROR:")
        assert audit.Range("C5:E9").Value2 == before
        passed("legacy flags retained and unknown audit statuses rejected before replacement")
        u = audit.Range("C27").Value2
        stress = audit.Range("C29").Value2
        assert 101 < stress < 102
        audit.Range("C19").Value2 = "mm / MPa"
        np.testing.assert_allclose([audit.Range("C27").Value2, audit.Range("C29").Value2],
                                   [u * 1000, stress * .001])
        assert book.Worksheets("内点結果").Range("I6").Value2 == stress
        passed("unit changes affect only the summary", stress_kPa=stress)
        pdf, copy = path / "summary.pdf", path / "snapshot.xlsm"
        good(app, book, "API_SaveRecord", str(pdf), True)
        assert pdf.read_bytes().startswith(b"%PDF")
        (Path(__file__).parent / "qa_stage3" / "summary.pdf").write_bytes(pdf.read_bytes())
        good(app, book, "API_SaveRecord", str(copy), False)
        assert run(app, book, "API_SaveRecord", str(copy), False).startswith("ERROR:")
        saved = app.Workbooks.Open(str(copy), 0, True)
        try:
            assert saved.Worksheets("精度確認").Range("C9").Value2 == "要確認"
            assert saved.Worksheets("操作").Range("B49").Value2 == 2
        finally:
            saved.Close(False)
        op.Range("B49").Value2 = 6
        assert run(app, book, "API_SaveRecord", str(path / "stale.pdf"), True).startswith("ERROR:")
        passed("native PDF and save-copy preserve warnings, stale export blocked")


if __name__ == "__main__":
    main()
