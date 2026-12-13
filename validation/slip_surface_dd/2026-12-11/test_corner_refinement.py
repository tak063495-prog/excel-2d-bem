import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from elasticbem.corner_ground import CornerGround
from elasticbem.integral_ground import Parent
from elasticbem.precision import json_safe
from elasticbem.quadratic_ground import QuadraticConvergenceError, audit_sites

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"tools"/"exssas"))
from corner_refinement import refine_corner
from exssas_ground import audit_geometry
from run_plastic import continuum_model
import run_quadratic


def model():
    data = dict(kh=0, gamma_water=10, ground=[[0, 1], [4, 3]],
                water=[[0, -1], [4, -1]], loads=[], source={"sha256": "d"*64},
                layers=[dict(id=1, polygon=[[0, 0], [4, 0], [4, 3], [0, 1], [0, 0]],
                             cohesion=0, phi=30, gamma_t=18, gamma_sat=20)])
    data["audit"] = audit_geometry(data)
    return continuum_model(data, factor=1.15, spacing=4/3,
                           cell_area=8/2.25, cohesionless_area=8/2.25)


def area(t):
    a, b, c = np.asarray(t)
    return .5 * np.linalg.det([b-a, c-a])


def test_corner_refinement_preserves_geometry_and_conditions():
    original = model()
    before = copy.deepcopy(original)
    refined = refine_corner(original, [0., 1.], levels=1, fraction=.5)
    r0, r1 = original["regions"][0], refined["regions"][0]
    assert original == before
    assert len(r1["elements"]) == len(r0["elements"]) + 2
    assert len(r1["plastic_support"]) == len(r0["plastic_support"]) + 4
    assert all(area(c["vertices"]) > 0 for c in r1["plastic_support"])
    assert sum(abs(area(c["vertices"])) for c in r1["plastic_support"]) == pytest.approx(
        sum(abs(area(c["vertices"])) for c in r0["plastic_support"]))
    assert r1["boundary_conditions"][0]["elements"] == [0, 1]
    assert all(np.linalg.norm(np.asarray(v)-[0., 1.]) > 0 for v in r1["vertices"][1:])


def test_recursive_refinement_and_unrelated_numbering():
    r = refine_corner(model(), [0., 1.], levels=2, fraction=.5)["regions"][0]
    assert len(r["elements"]) == 15
    assert len(r["plastic_support"]) == 12
    assert r["boundary_conditions"][1]["elements"] == [3, 4, 5]
    assert r["boundary_conditions"][2]["elements"] == [6, 7, 8]


@pytest.mark.parametrize("bad", [[0., 1.001], [0., 0.5], [1.]])
def test_invalid_point(bad):
    with pytest.raises(ValueError):
        refine_corner(model(), bad)


def test_rejects_bad_parameters_and_curved_panel():
    with pytest.raises(ValueError):
        refine_corner(model(), [0., 1.], levels=0)
    with pytest.raises(ValueError):
        refine_corner(model(), [0., 1.], fraction=1.)
    changed = model()
    changed["regions"][0]["vertices"][1][0] += .01
    with pytest.raises(ValueError, match="curved"):
        refine_corner(changed, [0., 1.])
    with pytest.raises(ValueError, match="32-cell"):
        refine_corner(model(), [0., 1.], levels=8)


def test_controls_and_audit_are_independent(tmp_path):
    refined = refine_corner(model(), [0., 1.])
    p = CornerGround(refined, [0., 1.])
    assert p.junction == (12, 0)
    assert len(p.guards) == 252+84*p.m
    assert len(p.jump(p.zb)) == 10
    assert np.array_equal(p.jump(p.zb)[-2:], p.corner_gap(p.zb))
    _, points = run_quadratic.probe_groups(p, None)
    assert len(points) == 120+60*p.m
    assert len(p.check_points(points)[0]) == len(audit_sites())*p.m+len(points)
    path = tmp_path/"probes.json"
    path.write_text(json.dumps(dict(duplicate=[p.guards[0].tolist()])))
    with pytest.raises(ValueError, match="independent"):
        run_quadratic.probe_groups(p, path)
    with pytest.raises(ValueError, match="strictly inside"):
        p.check_points([[0., 1.]])
    p.map_budget = 1
    with pytest.raises(ValueError, match="memory"):
        p.check_points(points)


def test_retry_uses_committed_state_once_and_keeps_unweighted_finish(monkeypatch):
    p = object.__new__(CornerGround)
    parent = Parent(np.array([1., 2.]), np.zeros((1, 3)))
    calls = []

    def attempt(sine, previous, x, *, schedule=None):
        assert previous is parent and sine == .5
        np.testing.assert_array_equal(x, [1., 2.])
        calls.append(schedule)
        x[:] = 0.
        if schedule is None:
            raise QuadraticConvergenceError([50, 65, 360])
        assert schedule[-1] == (0., 360)
        return x, [30, 20]

    monkeypatch.setattr(p, "_solve", attempt)
    _, counts = p.solve_coefficients(.5, parent)
    assert len(calls) == 2 and counts == [50, 65, 360, 30, 20]
    np.testing.assert_array_equal(parent.coefficients, [1., 2.])


def test_additional_yield_excess_remains_in_verdict():
    audit = dict(retained_excess=[.01, 0., .09], passed=False,
                 maximum_normalized_yield_excess=.09)
    run_quadratic.summarize_groups(audit, {"extra": [[1., 2.], [3., 4.]]}, 1)
    assert audit["retained_excess"] == [.01]
    assert not audit["passed"] and audit["maximum_normalized_yield_excess"] == .09
    assert audit["probe_groups"]["extra"] == dict(samples=2, over_limit=1,
        maximum_normalized_yield_excess=.09, worst=[3., 4.])


def test_corner_path_preserves_peaks_and_replays_material(tmp_path):
    m = model()
    m["load_steps"] = [.5, 1., 2.]
    original = dict(strength_factor=1.15, initial_strength_factor=1.,
                    strength_path=[dict(fs=f) for f in (1.05, 1.1, 1.15)],
                    accepted_state=dict(factors=m["load_steps"]+[2.]*3),
                    spatial_audit=dict(worst=dict(point=[.5208333333333333, 1.2083333333333333])))
    (tmp_path/"model.json").write_text(json.dumps(json_safe(m)), encoding="utf8")
    (tmp_path/"result.json").write_text(json.dumps(original), encoding="utf8")
    path = Path(run_quadratic.__file__).with_name("corner_probes_example.json")
    out = tmp_path/"refined"
    result = run_quadratic.run(tmp_path, out, corner=[0., 1.], probes=path)
    assert result["cells"] == 8 and result["boundary_dof"] == 78
    assert result["global_safety_factor"] is result["safety_factor_estimate"] is None
    assert len(result["stages"]) == 4 and result["sampled_integral_flow_passed"]
    assert result["status"] == "SAMPLED_INTEGRAL_FLOW_PASSED"
    assert not result["sampled_flow_passed"]
    for stage in result["stages"]:
        a = stage["audit"]
        assert a["samples"] == 1594 and a["retained_count"] == 1
        assert a["integral"]["probes"]["maximum_normalized_integral_residual"] <= 1e-8
        assert a["integral"]["fitting"]["maximum_cell_average_error_kPa"] <= 1e-8
        for key, n in (("fixed_corner", 25), ("fixed_surface", 104)):
            group = a["probe_groups"][key]
            assert group["samples"] == n and group["over_limit"] == 0
        assert a["passed"] == (a["maximum_normalized_yield_excess"] <= .05)
    saved = json.loads((out/"quadratic.json").read_bytes())
    saved["stages"][0]["audit"]["probe_groups"]["fixed_corner"]["samples"] = 24
    with pytest.raises(ValueError, match="audit"):
        run_quadratic.check_saved_stage(saved["stages"][0], result["stages"][0])
    with pytest.raises(ValueError, match="protocol"):
        run_quadratic.run(tmp_path, tmp_path/"other", out/"quadratic.json", corner=[0., 1.], levels=2)
