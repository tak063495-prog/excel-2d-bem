"""Inspect the standard Excel release on CI without automating desktop Excel."""
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "outputs" / "bem_vba_stage3"
BOOK = OUT / "Elastic_BEM_VBA_Full.xlsm"


def test_native_package_has_the_expected_actions_and_home_page():
    with ZipFile(BOOK) as book:
        assert book.testzip() is None
        assert b"macroEnabled" in book.read("[Content_Types].xml")
        assert len(book.read("xl/vbaProject.bin")) > 0
        xml = ET.fromstring(book.read("xl/workbook.xml"))
        assert xml.find(".//{*}absPath") is None
        assert not ET.fromstring(book.read("docProps/core.xml")).findtext("{*}lastModifiedBy")
        sheets = [node.attrib["name"] for node in xml.find("{*}sheets")]
        active = int(xml.find("{*}bookViews/{*}workbookView").get("activeTab", 0))
        assert sheets[active] == "ホーム"
        assert {"分布図", "断面比較", "メッシュ表示", "精度確認", "操作", "輪郭2D", "内点結果"} <= set(sheets)
        actions = {node.get("macro") for name in book.namelist()
                   if re.fullmatch(r"xl/drawings/drawing\d+\.xml", name)
                   for node in ET.fromstring(book.read(name)).iter() if node.get("macro")}
    sources = [p for p in (ROOT / "vba_src").glob("*.bas") if p.name != "BEM_EXSSAS.bas"]
    public = {name for p in sources for name in re.findall(
        r"(?im)^Public Sub (BEM_\w+)\(", p.read_text(encoding="utf-8"))}
    assert {"BEM_Section", "BEM_KeepSection", "BEM_SectionPDF", "BEM_ApplySelection",
            "BEM_Solve", "BEM_PlotFields", "BEM_CompareAccuracy", "BEM_ImportContour"} <= actions
    assert actions <= public


def test_release_matches_working_files_and_standard_sources():
    sources = {p.name: p for p in (ROOT / "vba_src").iterdir()
               if p.suffix in (".vba", ".cls", ".bas") and p.name != "BEM_EXSSAS.bas"}
    assert set(sources) == {p.name for p in (OUT / "vba_utf8").iterdir() if p.is_file()}
    for name, source in sources.items():
        assert source.read_text(encoding="utf-8") == (OUT / "vba_utf8" / name).read_text(
            encoding="utf-8"), name
    with ZipFile(OUT.parent / "Elastic_BEM_VBA_Stage3.zip") as archive:
        assert archive.testzip() is None
        files = {p.relative_to(OUT).as_posix(): p for p in OUT.rglob("*")
                 if p.is_file() and not p.name.startswith("~$")}
        assert sorted(archive.namelist()) == sorted(files)
        for name, path in files.items():
            shipped, local = archive.read(name), path.read_bytes()
            if path.suffix in (".xlsm", ".npz") or name.startswith("vba/"):
                assert shipped == local, name
            else:
                assert shipped.replace(b"\r\n", b"\n") == local.replace(b"\r\n", b"\n"), name
                assert not re.search(rb"[a-z]:[\\/]+Users[\\/]", shipped, re.I), name


def test_release_reports_and_saved_reference_fields():
    result = json.loads((OUT / "検証結果.json").read_text(encoding="utf-8"))
    checks = result["tests"]
    assert result["all_passed"] and all(item["status"] == "PASS" for item in checks)
    assert result["pass_count"] == len(checks) == len({item["test"] for item in checks})
    included = {item.get("source_report") for item in checks}
    assert {"geometry_regression.json", "accuracy_regression.json", "sections_regression.json",
            "field_view_regression.json", "refinement_regression.json"} <= included
    sample = OUT / "example"
    report = json.loads((sample / "report.json").read_text(encoding="utf-8"))
    assert report["all_requested_checks_passed"]
    assert report["linear_solver"]["converged"] and report["linear_solver"]["DOF"] == 384
    with np.load(sample / "solution.npz", allow_pickle=False) as saved:
        assert json.loads(str(saved["model_json"])) == json.loads(
            (sample / "model.json").read_text(encoding="utf-8-sig"))
        np.testing.assert_allclose(saved["region_0_interior_stress"][0],
                                   np.diag([100., 0., 30.]), atol=.001, rtol=0)

def test_optional_package_matches_standard_workbook_and_runtime():
    import hashlib
    import importlib.util
    import io

    module = ROOT / "tools/exssas/package_excel.py"
    spec = importlib.util.spec_from_file_location("package_excel", module)
    pack = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pack)
    with ZipFile(OUT.parent / "Elastic_BEM_Python.zip") as archive:
        assert archive.testzip() is None
        runtime = pack.sources()
        assert set(archive.namelist()) == set(runtime) | {
            pack.BOOK, "はじめに.md", "requirements-python312.txt", "build.json"}
        assert not any("results/" in key or "__pycache__" in key for key in archive.namelist())
        for key, path in runtime.items():
            assert archive.read(key).replace(b"\r\n", b"\n") == path.read_bytes().replace(b"\r\n", b"\n")
        report = json.loads(archive.read("build.json"))
        assert report["passed"] and report["input_invalidation_passed"]
        assert report["clean_inputs"] and not report["summary_readback_passed"]
        for path in (ROOT / "vba_src/BEM_EXSSAS.bas", module.parent / "BEM_Advanced.bas",
                     module.parent / "workbook_event.vba"):
            assert hashlib.sha256(path.read_bytes()).hexdigest() == report["launcher_sources"][path.name]
        assert report["source_sha256"] == hashlib.sha256(BOOK.read_bytes()).hexdigest()
        workbook = archive.read(pack.BOOK)
        assert report["workbook_sha256"] == hashlib.sha256(workbook).hexdigest()
        with ZipFile(io.BytesIO(workbook)) as optional:
            assert optional.testzip() is None and "xl/vbaProject.bin" in optional.namelist()
            xml = ET.fromstring(optional.read("xl/workbook.xml"))
            assert xml.find(".//{*}absPath") is None
            names = [node.attrib["name"] for node in xml.find("{*}sheets")]
            assert names[:2] == ["解析ツール", "EXSSAS安全率"] and len(names) == 20
            assert not any(re.search(rb"[a-z]:[\\/]+Users[\\/]", optional.read(key), re.I)
                           for key in optional.namelist())
