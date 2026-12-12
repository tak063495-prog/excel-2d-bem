"""Native end-to-end check of the distributed optional workbook. Requires Windows Excel."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import time

import win32com.client


def check(workbook, folder):
    root = Path(__file__).resolve().parents[2]
    target = folder / workbook.name
    shutil.copyfile(workbook, target)
    for relative in ("source/elastic_bem_unified/elasticbem", "tools/exssas"):
        shutil.copytree(root / relative, folder / relative,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    model = Path("outputs/bem_vba_stage3/example/model.json")
    (folder / model).parent.mkdir(parents=True)
    shutil.copyfile(root / model, folder / model)
    win32com.client.gencache.GetClassForCLSID = lambda _: None
    app = win32com.client.DispatchEx("Excel.Application")
    app.Visible = app.DisplayAlerts = app.EnableEvents = False
    app.AutomationSecurity = 1
    book = None
    try:
        book = app.Workbooks.Open(str(target), 0, True)
        app.EnableEvents = True
        panel = book.Worksheets("解析ツール")
        assert not panel.Range("E5").Value2
        panel.Range("E5").Value2 = sys.executable

        def run(action):
            return app.Run(f"'{book.Name}'!API_Advanced{action}")

        examples = panel.Range("E4").Validation.Formula1.split(",")
        assert len(examples) == 8
        for name in examples:
            panel.Range("E4").Value2 = name
            assert panel.Range("E14").Value2 is None and panel.ChartObjects().Count == 0
            response = run("Run")
            assert response.startswith("OK: "), response
            out = Path(response[4:])
            assert out.parent == folder / "results"
            until = time.monotonic() + 180
            while not (out / "analysis.tsv").is_file() and time.monotonic() < until:
                time.sleep(.25)
            response = run("Refresh")
            assert response.startswith("OK: "), (name, response)
            assert panel.ChartObjects().Count == 1 and panel.Range("E14").Value2 is not None
            chart = panel.ChartObjects(1).Chart
            assert chart.SeriesCollection(1).Points().Count > 0
            data = json.loads((out / "result.json").read_text(encoding="utf-8"))
            if "基礎" in name:
                reference = data["result"]["solid"]["mean_settlement_m"] * 1000
                assert abs(panel.Range("E21").Value2 - reference) < 1e-9
                path = folder / "tools/exssas/footing_example.json"
                path.write_bytes(path.read_bytes() + b"\n")
                assert "変更" in run("Refresh") and panel.Range("E14").Value2 is None
                assert panel.ChartObjects().Count == 0
            print("PASS", name, flush=True)
    finally:
        if book is not None:
            book.Close(False)
        app.Quit()
    assert hashlib.sha256(target.read_bytes()).digest() == hashlib.sha256(workbook.read_bytes()).digest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="BEM Excel ") as tmp:
        check(args.workbook.resolve(), Path(tmp))
