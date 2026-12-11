from pathlib import Path
import sys
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'tools/exssas'))
import excel_runner


def test_existing_output_is_preserved_before_importing_or_starting_solver(tmp_path,monkeypatch):
    marker=tmp_path/'excel_summary.tsv';marker.write_bytes(b'previous verified result')
    monkeypatch.setattr(sys,'argv',['excel_runner.py','input.xlsm','--out',str(tmp_path)])
    with pytest.raises(SystemExit,match='preserved'):excel_runner.main()
    assert marker.read_bytes()==b'previous verified result'
    assert list(tmp_path.iterdir())==[marker]
