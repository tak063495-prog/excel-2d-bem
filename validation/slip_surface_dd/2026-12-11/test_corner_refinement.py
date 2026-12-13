import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from elasticbem.corner_ground import CornerGround, source_penalty_matrix
from elasticbem.integral_ground import Parent, IntegralGround
from elasticbem.precision import json_safe
from elasticbem.quadratic_ground import QuadraticConvergenceError, audit_sites

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"tools"/"exssas"))
from corner_refinement import refine_corner, repartition_surface
from exssas_ground import audit_geometry
from run_plastic import continuum_model
import run_quadratic
import compare_quadratic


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


def test_repartition_keeps_geometry_and_all_restrained_conditions():
    m = refine_corner(model(), [0., 1.])
    before = copy.deepcopy(m)
    new = repartition_surface(m, [0., 1.], 3, 1)
    assert m == before
    a, b = m["regions"][0], new["regions"][0]
    assert a["plastic_support"] == b["plastic_support"]
    assert a["body_patches"] == b["body_patches"]
    assert a["boundary_conditions"][:-1] == b["boundary_conditions"][:-1]
    assert len(b["elements"]) == len(a["elements"])-1
    free = b["boundary_conditions"][-1]["elements"]
    coords = np.array(b["vertices"])[np.array(b["elements"])[free]]
    np.testing.assert_allclose(coords[:, :, 1], 1+.5*coords[:, :, 0])
    np.testing.assert_allclose(coords[:, 0, 0], [4., 8/3, 4/3, 2/3])
    np.testing.assert_allclose(coords[:, 1], coords[:, [0, 2]].mean(axis=1))
    assert len(CornerGround(new, [0., 1.], joint_controls=True).guards) > len(
        CornerGround(new, [0., 1.]).guards)
    # A bend, a load or a missing panel must never get silently flattened.
    for bad in ("bend", "load", "missing"):
        r = copy.deepcopy(m)
        region = r["regions"][0]
        bc = region["boundary_conditions"][-1]
        if bad == "bend":
            region["vertices"][region["elements"][bc["elements"][0]][2]][1] += .1
        elif bad == "load":
            bc["values"][1] = 1.
        else:
            bc["elements"].pop()
        with pytest.raises(ValueError):
            repartition_surface(r, [0., 1.], 3, 1)


def test_source_penalty_pairs_reversed_edge_and_vanishes_on_replay(monkeypatch):
    triangles = np.array([[[0., 0.], [1., 0.], [0., 1.]],
                          [[0., 1.], [1., 0.], [1., 1.]]])
    R = source_penalty_matrix(triangles)
    x = np.arange(24, dtype=float)
    v = x.reshape(2, 6, 2)
    jump = v[0, [1, 4, 2]]-v[1, [1, 3, 0]]
    assert np.linalg.norm(R@x)**2 == pytest.approx(x@x+np.sum(jump**2))
    q = object.__new__(CornerGround)
    q.source_regularizer = R
    monkeypatch.setattr(IntegralGround, "evaluate", lambda *args: (np.ones(1), np.ones((1, 24))))
    values, jac = q.evaluate(x, .5, None, .03)
    np.testing.assert_allclose(values[1:], .03*R@x)
    np.testing.assert_allclose(jac[1:], .03*R)
    residual, jac = q.evaluate(x, .5, None, 0.)
    assert residual.shape == (1,) and jac.shape == (1, 24)


def test_mesh_comparison_rejects_ineligible_fields_and_counts_both_shear_entries():
    a = dict(status="SAMPLED_INTEGRAL_FLOW_PASSED", sampled_integral_flow_passed=True,
             sampled_yield_passed=True, stages=[{}], strength_factors=[1.],
             input_hashes=["model", "path"], corner_refinement=dict(levels=1, point=[0, 1]),
             cells=8, boundary_dof=78)
    b = dict(a, corner_refinement=dict(a["corner_refinement"], levels=2), cells=12, boundary_dof=90)
    compare_quadratic._check_pair(a, b)
    for patch in (dict(sampled_yield_passed=False), dict(stages=[]), dict(input_hashes=["other"]),
                  dict(boundary_dof=78), dict(cells=8), dict(corner_refinement=dict(levels=2, point=[0, 0]))):
        with pytest.raises(ValueError):
            compare_quadratic._check_pair(a, dict(b, **patch))
    d = compare_quadratic._difference(np.zeros((1, 4)), np.array([[0., 0., 3., 2.]]))
    assert d[0] == pytest.approx(np.sqrt(17.))


def test_mesh_comparison_checks_earlier_steps_and_fixed_locations(tmp_path, monkeypatch):
    reference = dict(status="SAMPLED_INTEGRAL_FLOW_PASSED", sampled_integral_flow_passed=True,
                     sampled_yield_passed=True, stages=[{}, {}], strength_factors=[1., 1.1],
                     input_hashes=["model", "path"])
    sources = [tmp_path/"a.json", tmp_path/"b.json"]
    for i, path in enumerate(sources, 1):
        scenario = dict(reference, corner_refinement=dict(levels=i, point=[0, 1], original_cells=4),
                        cells=4+4*i, boundary_dof=66+12*i)
        path.write_text(json.dumps(scenario))
    probes = tmp_path/"points.json"
    probes.write_text(json.dumps(dict(test=[[.1, .9]])))

    def replay(trial, out, verify, **options):
        out.mkdir()
        for i in (1, 2):
            table = np.zeros((2, 18))
            table[-1, 1:3] = [.1, .9]
            if i == 1 and options["levels"] == 2:
                table[-1, 12] = 2.
            np.savetxt(out/f"probes_{i:02}.csv", table, delimiter=",", header="test")
        return json.loads(verify.read_bytes())

    monkeypatch.setattr(compare_quadratic, "run", replay)
    r = compare_quadratic.compare(tmp_path, *sources, probes, tmp_path/"output", stress_limit_kpa=2.)
    assert r["status"] == "UNRESOLVED_STRESS_DIFFERENCE"
    assert r["maximum_local_kPa"] == pytest.approx(np.sqrt(8.))
    assert r["stages"][1]["maximum_local_kPa"] == 0.
    assert r["global_safety_factor"] is None and not r["sampled_difference_passed"]
    r = compare_quadratic.compare(tmp_path, *sources, probes, tmp_path/"measured")
    assert r["status"] == "MEASURED_ONLY" and r["sampled_difference_passed"] is None
    probes.write_text(json.dumps(dict(test=[[.1, .8]])))
    with pytest.raises(ValueError, match="coordinates"):
        compare_quadratic.compare(tmp_path, *sources, probes, tmp_path/"moved")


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


def test_vertex_controls_cover_incident_cells_but_not_boundary_vertices(tmp_path):
    model1 = repartition_surface(refine_corner(model(), [0., 1.]), [0., 1.], 3, 1)
    before = CornerGround(model1, [0., 1.])
    p = CornerGround(model1, [0., 1.], vertex_controls=True)
    np.testing.assert_array_equal(p.guards[:len(before.guards)], before.guards)
    assert p.monitors == before.monitors
    new = p.guards[len(before.guards):]
    # Each of two internal vertices has five incident cells. The vertex
    # (2, 2) is partway along a surface panel after redistribution.
    assert new.shape == (60, 2)
    assert len(np.unique(new, axis=0)) == len(new)
    for tri in p.vertices:
        coords = np.linalg.solve((tri[1:]-tri[0]).T, (new-tri[0]).T).T
        bary = np.column_stack((1-coords.sum(axis=1), coords))
        inside = bary[bary.min(axis=1) > 0.]
        for j, (x, y) in enumerate(tri):
            d = 1-inside[inside.argmax(axis=1) == j, j]
            if y == 0. or x in (0., 4.) or y == 1.+.5*x:
                assert len(d) == 0
            else:
                np.testing.assert_allclose(np.sort(d), np.repeat([.0075, .02], 3))
    path = tmp_path/"points.json"
    path.write_text(json.dumps({"near_vertex": [new[0].tolist()]}))
    with pytest.raises(ValueError, match="independent"):
        run_quadratic.probe_groups(p, path)


def test_vertex_controls_skip_panels_without_interior_vertices():
    p = CornerGround(refine_corner(model(), [0., 1.]), [0., 1.])
    mesh = p.regions[0]["mesh"]
    p.vertices = np.array([[[0., 0.], [4., 0.], [2., 2.]]])
    assert p._vertex_sites(mesh).shape == (0, 2)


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
    with pytest.raises(ValueError, match="protocol"):
        run_quadratic.run(tmp_path, tmp_path/"changed", out/"quadratic.json",
                          corner=[0., 1.], vertex_controls=True)
    with pytest.raises(ValueError, match="require --corner"):
        run_quadratic.run(tmp_path, tmp_path/"no_corner", vertex_controls=True)
