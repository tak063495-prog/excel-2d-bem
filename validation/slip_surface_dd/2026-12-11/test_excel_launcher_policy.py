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


def test_launcher_writes_unresolved_summary_after_failure(tmp_path, monkeypatch):
    source=tmp_path/'input.xlsm'
    source.write_bytes(b'input')
    output=tmp_path/'run'
    monkeypatch.setattr(sys,'argv',['excel_runner.py',str(source),'--out',str(output)])
    with pytest.raises(SystemExit, match='2'):
        excel_runner.main()
    assert (output/'excel_summary.tsv').exists()
    assert 'UNRESOLVED_LAUNCHER' in (output/'excel_summary.tsv').read_text(encoding='utf-16')


def test_solver_owns_new_directory_and_publishes_result(tmp_path, monkeypatch):
    import types
    output = tmp_path / 'new-run'
    def solve():
        output.mkdir(exist_ok=False)
        (output / 'result.json').write_text('{"status":"CONVERGED_FIXED_STRENGTH_TRIAL"}')
    monkeypatch.setitem(sys.modules, 'run_plastic', types.SimpleNamespace(main=solve))
    monkeypatch.setattr(sys, 'argv', ['excel_runner.py', 'input.xlsm', '--out', str(output)])
    excel_runner.main()
    assert 'CONVERGED_FIXED_STRENGTH_TRIAL' in (output / 'excel_summary.tsv').read_text(encoding='utf-16')
