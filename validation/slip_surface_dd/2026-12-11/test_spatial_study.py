"""Study publication requires independent spatial and displacement checks."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"tools"/"exssas"))
from spatial_study import assess_pair
from run_stability import compare
import run_srm


def trial(dof, count):
    return dict(source_sha256="abc", status="CONVERGED_SRM_ESTIMATE",
                safety_factor_estimate=1.02, spatial_audit={"passed": True},
                measurements=dict(boundary_dof=dof, cells=count, exterior_rms_displacement_m=.003,
                                  plastic_area_fraction=.15))


def test_same_factor_is_not_sufficient_to_pass():
    first, second = trial(24, 2), trial(48, 4)
    check = lambda a, b: assess_pair(a, b, .01, .05, .02)["passed"]
    assert not check(first, first)
    assert check(first, second)
    for key, value in (("cells", 2), ("exterior_rms_displacement_m", .005),
                       ("plastic_area_fraction", .18)):
        changed = deepcopy(second)
        changed["measurements"][key] = value
        assert not check(first, changed)
    second["spatial_audit"]["passed"] = False
    assert not check(first, second)
    screen = {"best_by_method": {"bishop": {"factor": 1.23}}}
    assert compare(screen, "abc", second)["reported_bem_estimate"] is None
    assert compare(screen, "abc", first)["differences_lem_minus_bem"]["bishop"] == pytest.approx(.21)
    with pytest.raises(ValueError, match="source"):
        compare(screen, "other", first)


def test_diagnostic_endpoint_has_no_global_factor(tmp_path, monkeypatch):
    from exssas_ground import audit_geometry
    slope = dict(kh=0, gamma_water=10, ground=[[0, 1], [4, 3]],
                 water=[[0, -1], [4, -1]], loads=[], source={"sha256": "b"*64},
                 layers=[dict(id=1, polygon=[[0, 0], [4, 0], [4, 3], [0, 1], [0, 0]],
                              cohesion=25, phi=30, gamma_t=18, gamma_sat=20)])
    slope["audit"] = audit_geometry(slope)
    monkeypatch.setattr(run_srm, "read_ground", lambda path: slope)
    folder = tmp_path/"checkpoint"
    monkeypatch.setattr(sys, "argv", ["run_srm.py", "fixture", "--out", str(folder),
                        "--spacing", "2", "--cell-area", "8", "--stop-fs", "1.06",
                        "--step", ".04", "--layer", "1,10000,.3,3"])
    run_srm.main()
    report = json.loads((folder/"result.json").read_text(encoding="utf-8"))
    assert report["status"] == "DIAGNOSTIC_PATH_COMPLETE", report.get("error")
    assert report["strength_factor"] == pytest.approx(1.06)
    assert report["safety_factor_estimate"] is None and report["global_safety_factor"] is None
    assert report["measurements"]["cells"] == 2
    assert "equivalent_plastic_strain" in (folder/"plastic_cells.vtk").read_text()
    assert len((folder/"plastic_cells.csv").read_text().splitlines()) == 3
