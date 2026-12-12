"""Bundle the clean optional workbook with its runtime and public examples."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
BOOK = "Elastic_BEM_EXSSAS.xlsm"


def sources():
    files = [ROOT / "LICENSE", ROOT / "outputs/bem_vba_stage3/example/model.json",
             HERE / "README.md", HERE / "start_excel.md", HERE / "requirements.txt"]
    files.extend((ROOT / "source/elastic_bem_unified/elasticbem").rglob("*.py"))
    files.extend(HERE.glob("*_example.json"))
    files.extend((HERE / "examples").glob("*.json"))
    files.extend(p for p in HERE.glob("*.py") if p.name not in
                 ("build_excel.py", "package_excel.py", "verify_excel_analysis.py"))
    return {p.relative_to(ROOT).as_posix(): p for p in files}


def package(folder, out):
    workbook = folder / BOOK
    report = json.loads((folder / "build.json").read_text(encoding="utf-8"))
    if (not report["passed"] or not report["clean_inputs"] or report["summary_readback_passed"]
            or hashlib.sha256(workbook.read_bytes()).hexdigest() != report["workbook_sha256"]
            or hashlib.sha256((ROOT / "outputs/bem_vba_stage3/Elastic_BEM_VBA_Full.xlsm")
                              .read_bytes()).hexdigest() != report["source_sha256"]):
        raise ValueError("Build a clean optional workbook from the current standard release")
    for path in (ROOT / "vba_src/BEM_EXSSAS.bas", HERE / "BEM_Advanced.bas", HERE / "workbook_event.vba"):
        if hashlib.sha256(path.read_bytes()).hexdigest() != report["launcher_sources"][path.name]:
            raise ValueError(f"Source changed after the optional build: {path.name}")
    with ZipFile(workbook) as book:
        if any(re.search(rb"[A-Za-z]:[\\/]+Users[\\/]", book.read(k), re.I) for k in book.namelist()):
            raise ValueError("Personal path in workbook")
    with ZipFile(out, "x", compression=ZIP_DEFLATED) as archive:
        archive.write(workbook, BOOK)
        archive.write(folder / "build.json", "build.json")
        archive.write(HERE / "start_excel.md", "はじめに.md")
        archive.write(HERE / "requirements-python312.txt", "requirements-python312.txt")
        for key, path in sorted(sources().items()):
            archive.write(path, key)
    with ZipFile(out) as archive:
        if archive.testzip() is not None:
            raise ValueError("Archive integrity check failed")
    print(out, hashlib.sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Clean output directory of build_excel.py")
    parser.add_argument("out", type=Path, help="New .zip file")
    args = parser.parse_args()
    package(args.folder, args.out)
