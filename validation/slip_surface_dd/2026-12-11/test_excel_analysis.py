"""The optional workbook consumes the same numerical output as the command line."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "tools/exssas/excel_analysis.py"


def launch(out, kind, *args):
    return subprocess.run([sys.executable, "-X", "utf8", str(SCRIPT), kind, "--out", str(out),
                           *map(str, args)], cwd=out.parent, capture_output=True)


def test_no_overwrite(tmp_path):
    out = tmp_path / "existing"
    out.mkdir()
    marker = out / "result.json"
    marker.write_text("preserve")
    assert launch(out, "ground").returncode != 0
    assert marker.read_text() == "preserve"


@pytest.mark.parametrize("kind,source", [("biot", "unconfined"), ("plate", "footing"),
                                         ("transient", "ground")])
def test_incompatible_type_writes_error_without_plot(tmp_path, kind, source):
    out = tmp_path / kind
    result = launch(out, kind, "--input", SCRIPT.parent / f"{source}_example.json")
    assert result.returncode and (out / "launcher_error.txt").exists()
    assert (out / "analysis.tsv").read_text(encoding="utf-16").startswith("status\tERROR\t")
    assert not (out / "profile.tsv").exists()


@pytest.mark.parametrize("kind,metric", [
    ("ground", "最終地表変位"), ("footing", "BEM 基礎の平均沈下"), ("plate", "地盤の境界自由度"),
    ("biot", "最終の地表最大沈下"), ("transient", "最大動水勾配"), ("unconfined", "最終の最低水頭"),
    ("stability", "有効な試行数"), ("structure", "境界最大変位量")])
def test_packaged_examples(tmp_path, kind, metric):
    out = tmp_path / ("解析 結果 " + kind)
    args = []
    if kind == "stability":
        args = ["--input", SCRIPT.parent / "search_example.json",
                "--model", SCRIPT.parent / "slope_example.json"]
    result = launch(out, kind, *args)
    errors = out / "launcher_error.txt"
    assert result.returncode == 0, (errors.read_text(encoding="utf-8") if errors.exists()
                                   else result.stderr.decode(errors="replace"))
    data = json.loads((out / "result.json").read_text(encoding="utf-8"))
    rows = [r.split("\t") for r in (out / "analysis.tsv").read_text(encoding="utf-16").splitlines()]
    assert rows[:2] == [["status", "OK", ""], ["analysis", kind, ""]]
    assert rows[2][1] == hashlib.sha256((out / "input.json").read_bytes()).hexdigest()
    if kind in ("structure", "stability", "transient"):
        assert rows[2][2] == hashlib.sha256((out / "source_model.json").read_bytes()).hexdigest()
    assert all(len(row) == 3 for row in rows)
    numbers = {key: value for key, value, _ in rows[3:]}
    assert 3 <= len(numbers) <= 14 and float(numbers[metric]) > 0
    points = (out / "profile.tsv").read_text(encoding="utf-16").splitlines()
    assert 2 <= len(points) <= 202
    for line in points[1:]:
        x, y = map(float, line.split("\t"))
    if kind == "footing":
        assert float(numbers[metric]) == data["result"]["solid"]["mean_settlement_m"] * 1000
        assert float(numbers["梁モデルの平均沈下"]) == data["result"]["frame_mean_settlement_m"] * 1000
    elif kind == "transient":
        assert (out / "seepage/seepage.vtk").exists()
        assert data["mechanical"]["all_requested_checks_passed"]
    elif kind == "stability":
        assert numbers["BEM 全体安全率"] == "この画面では未評価"
