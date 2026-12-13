"""Prescribed-pressure load continuation and spatial convergence safeguards."""
from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np
import pytest
from shapely.geometry import Polygon
from shapely.ops import unary_union

from elasticbem.elastoplastic import NonlinearError
from elasticbem.prescribed_plastic import PrescribedPlasticProblem

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"tools"/"exssas"))
import run_srm
from audit_plastic import audit
from cell_refinement import apply_splits, plan_refinement
from exssas_ground import audit_geometry
from run_plastic import continuum_model


@pytest.fixture
def slope():
    data = dict(kh=0, gamma_water=10, ground=[[0, 1], [4, 3]],
                water=[[0, -1], [4, -1]], loads=[], source={"sha256": "d"*64},
                layers=[dict(id=1, polygon=[[0, 0], [4, 0], [4, 3], [0, 1], [0, 0]],
                             cohesion=0, phi=30, gamma_t=18, gamma_sat=20)])
    data["audit"] = audit_geometry(data)
    return data


def test_secant_seed_only_accelerates_the_same_load_stage(slope, monkeypatch):
    problem = PrescribedPlasticProblem(continuum_model(slope, spacing=2, cell_area=8))
    initial = problem.initial_state()
    first = problem.commit(initial, problem.trial(.1, initial))
    before = first.fingerprint()
    ordinary = problem.trial(.2, first)
    accelerated = problem.trial(.2, first, previous=initial)
    record = accelerated.report["load_predictor"]
    assert record["used"] and record["predicted_max"] < record["original_max"]
    assert accelerated.report["iterations"] < ordinary.report["iterations"]
    assert accelerated.report["residual_history"][-1] <= problem.tolerance
    assert accelerated.report["constitutive_stress_residual"] <= 1e-8
    np.testing.assert_allclose(accelerated.candidate.boundary_unknown,
                               ordinary.candidate.boundary_unknown, atol=1e-11)
    for old, new in zip(ordinary.candidate.plastic_states, accelerated.candidate.plastic_states):
        np.testing.assert_allclose(new.stress, old.stress, atol=1e-7)
        np.testing.assert_allclose(new.plastic_strain, old.plastic_strain, atol=1e-11)
    half = problem.commit(initial, problem.trial(.5, initial))
    gravity = problem.commit(half, problem.trial(1., half))
    assert "load_predictor" not in problem.trial(1.1, gravity, previous=half).report
    with pytest.raises(ValueError, match="consecutive"):
        problem.trial(1.1, gravity, previous=initial)

    solve = problem._solve_trial
    starts = []

    def reject_first(factor, parent, seed):
        starts.append(seed.copy())
        if len(starts) == 1:
            raise NonlinearError("NONLINEAR_LIMIT", "forced predictor failure")
        return solve(factor, parent, seed)

    monkeypatch.setattr(problem, "_solve_trial", reject_first)
    retry = problem.trial(.2, first, previous=initial)
    assert retry.report["load_predictor"]["retry_from_parent"] == "NONLINEAR_LIMIT"
    assert not retry.report["load_predictor"]["used"]
    np.testing.assert_array_equal(starts[1], problem.plastic_vector(first.plastic_states))
    assert retry.candidate.fingerprint() == ordinary.candidate.fingerprint()
    assert first.fingerprint() == before


def test_peak_on_median_is_kept_in_one_child_and_on_original_material():
    first = [[-2., 0.], [0., 0.], [-1., .5]]
    second = [[0., 0.], [2., 0.], [1., .5]]
    regions = [dict(plastic_support=[dict(vertices=tri)]) for tri in (first, second)]
    site = dict(cell=1, point=[1., .1])
    evidence = dict(maximum_normalized_yield_excess=.8,
                    cell_maximum_normalized_yield_excess=[.1, .8],
                    retained_points=[site], worst=site)
    generation, points = plan_refinement({"regions": regions}, evidence)
    assert points == [site["point"]] and len(generation) == 1
    assert generation[0][0] == 1 and generation[0][1] != .5
    apply_splits(regions, [generation], 100)
    assert regions[0]["plastic_support"] == [dict(vertices=first)]
    children = [Polygon(cell["vertices"]) for cell in regions[1]["plastic_support"]]
    from shapely.geometry import Point
    assert sum(c.contains(Point(points[0])) for c in children) == 1
    assert unary_union(children).symmetric_difference(Polygon(second)).area < 1e-14
    assert sum(c.area for c in children) == pytest.approx(Polygon(second).area)
    for bad in ([[0, .5], [0, .5]], [[3, .5]], [[0, float("nan")]], []):
        with pytest.raises(ValueError):
            apply_splits(deepcopy(regions), [bad], 100)
    with pytest.raises(MemoryError):
        apply_splits(deepcopy(regions), [[[0, .5]]], 3)


def test_local_refinement_reloads_and_rechecks_the_initial_peak(slope, monkeypatch, tmp_path):
    folder = tmp_path/"study"
    monkeypatch.setattr(run_srm, "read_ground", lambda path: slope)
    monkeypatch.setattr(sys, "argv", ["run_srm.py", "fixture", "--out", str(folder),
        "--spacing", str(2/1.5), "--cell-area", str(8/2.25),
        "--cohesionless-cell-area", str(8/2.25), "--levels", "2",
        "--spatial-limit", ".05", "--adaptive-cells", "--static-check"])
    run_srm.main()
    study = json.loads((folder/"study.json").read_bytes())
    assert study["status"] == "UNRESOLVED_MESH_STUDY" and study["safety_factor_estimate"] is None
    assert len(study["levels"]) == 2
    assert study["independent_static_check"]["status"] == "STATIC_FIELDS_VERIFIED"
    assert (folder/"static_check.json").is_file()
    first, second = [json.loads((folder/level["directory"]/"result.json").read_bytes())
                     for level in study["levels"]]
    assert [r["measurements"]["cells"] for r in (first, second)] == [4, 5]
    assert first["measurements"]["boundary_dof"] < second["measurements"]["boundary_dof"]
    for result in (first, second):
        assert result["status"] == "UNRESOLVED_SPATIAL_VALIDATION"
        assert result["global_safety_factor"] is None and result["safety_factor_estimate"] is None
        assert len(result["steps"]) == 20 and len(result["strength_path"]) == 3
        assert result["steps"][0]["factor"] == pytest.approx(.1)
        assert result["spatial_audit"]["centroid_maximum_normalized_yield_excess"] < 1e-8
        assert result["spatial_audit"]["maximum_normalized_yield_excess"] > .05
    a, b = first["spatial_audit"], second["spatial_audit"]
    assert b["area_weighted_mean_yield_excess_kPa"] < .6*a["area_weighted_mean_yield_excess_kPa"]
    assert b["offcentre_samples"] == 5*6 + 1
    comparison = study["levels"][1]["static_peak_comparison"]
    assert comparison["point"] == b["worst"]["point"] and comparison["bem_yield_excess_kPa"] > 2
    assert len(comparison["independent_limits"]) >= 4
    assert all(row["yield_excess_kPa"] < 1e-8 for row in comparison["independent_limits"])
    site, = b["retained_points"]
    assert site["point"] == a["worst"]["point"]
    assert b["regular_maximum_normalized_yield_excess"] < site["normalized_yield_excess"]
    assert b["maximum_normalized_yield_excess"] == site["normalized_yield_excess"]
    assert b["maximum_normalized_yield_excess"] < a["maximum_normalized_yield_excess"]
    # Rebuild the saved settings, not just the polygon displayed by the map.
    rebuilt = continuum_model(slope, factor=second["strength_factor"], **second["run_settings"])
    problem = PrescribedPlasticProblem(rebuilt)
    state = problem.restore(second["accepted_state"])
    unweighted = audit(problem, state)
    assert unweighted["area_weighted_mean_yield_excess_kPa"] == pytest.approx(
        b["area_weighted_mean_yield_excess_kPa"])
    with pytest.raises(ValueError, match="strictly inside"):
        audit(problem, state, retained_points=[[0., 0.]])
    # A peak retained from the coarser solve must veto an otherwise passing mesh.
    decision = run_srm.assess_spatial(problem, state, .36, retained_points=[site["point"]])
    assert decision["regular_maximum_normalized_yield_excess"] < .36 and not decision["passed"]


def _stalled_mesh(slope, *, median):
    """Reproduce two sensitive local partitions of the same 23-panel slope."""
    m = continuum_model(slope, factor=1.15, spacing=2/1.5**3, cell_area=8/2.25,
                        cohesionless_area=8/2.25, max_unknowns=8000, memory_mb=4096)
    supports = m["regions"][0]["plastic_support"]
    # Start with the one triangle bordering the entire inclined free face.
    top = next(s for s in supports if [0., 1.] in s["vertices"] and [4., 3.] in s["vertices"])
    rest = [s for s in supports if s is not top]
    triangles = [np.array([[4., 3.], [0., 1.], [2.25, 1.5]])]
    for selected in ([0], [0, 1] if median else [0, 1, 3]):
        children = []
        for i, v in enumerate(triangles):
            if i not in selected:
                children.append(v)
                continue
            longest = np.argmax(np.linalg.norm(np.roll(v, -1, axis=0)-v, axis=1))
            a, b, c = np.roll(v, -longest, axis=0)
            if median:
                q = (a+b+c)/3
                children.extend([[a, b, q], [b, c, q], [c, a, q]])
            else:
                ab, bc, ca = (a+b)/2, (b+c)/2, (c+a)/2
                children.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]])
        triangles = [np.asarray(x) for x in children]
    m["regions"][0]["plastic_support"] = [dict(vertices=v.tolist()) for v in triangles] + rest
    return m


def test_stalled_slope_restarts_but_must_solve_the_unmodified_equations(slope):
    problem = PrescribedPlasticProblem(_stalled_mesh(slope, median=False))
    parent = problem.initial_state()
    before = parent.fingerprint()
    trial = problem.trial(.1, parent)
    report = trial.report
    continuation = report["continuation"]
    assert problem.m == 16 and continuation["used"]
    assert continuation["iterations"] + report["iterations"] <= problem.maxiter
    assert continuation["stages"][-1]["original_max"] > 1e-8
    assert report["residual_history"][-1] <= problem.tolerance
    assert report["boundary_residual"] < 1e-8 and report["constitutive_stress_residual"] < 1e-8
    assert report["local_state_residual"] < 1e-8 and report["relative_force_imbalance"] < 1e-7
    state = problem.commit(parent, trial)
    assert state.factors == (.1,) and parent.fingerprint() == before
    p = problem.plastic_vector(state.plastic_states)
    raw = problem.reduced_residual(p, .1, parent)[0]
    assert np.max(abs(raw)) <= problem.tolerance


def test_failed_auxiliary_path_never_commits_a_partial_state(slope, monkeypatch):
    # Force the alternative branch search to return no acceptable candidate.
    monkeypatch.setattr("elasticbem.plastic_branch.branch_seed", lambda *args: None)
    problem = PrescribedPlasticProblem(_stalled_mesh(slope, median=True))
    parent = problem.initial_state()
    before = parent.fingerprint()
    assert problem.m == 10
    with pytest.raises(NonlinearError) as caught:
        problem.trial(.1, parent)
    assert caught.value.code in ("LINE_SEARCH_UNRESOLVED", "NONLINEAR_LIMIT")
    evidence = caught.value.report["continuation"]
    assert evidence["attempted"] and not evidence["used"] and evidence["stages"]
    assert parent.fingerprint() == before and parent.factors == ()


def test_original_ten_cell_slope_recovers_but_requires_branch_review(slope):
    from run_plastic import needs_branch_review
    problem = PrescribedPlasticProblem(_stalled_mesh(slope, median=True))
    parent = problem.initial_state()
    before = parent.fingerprint()
    trial = problem.trial(.1, parent)
    state = problem.commit(parent, trial)
    search = trial.report["continuation"]["branch_search"]
    assert problem.m == 10 and state.factors == (.1,)
    assert parent.fingerprint() == before and search["used"]
    assert search["candidates"] and search["evaluations"] > 0
    assert needs_branch_review({"steps": [trial.report]})
    assert needs_branch_review({"strength_path": [{"trial": trial.report}]})
    assert not needs_branch_review({"steps": [{}]})
    assert trial.report["relative_force_imbalance"] <= 1e-7
    assert trial.report["constitutive_stress_residual"] <= 1e-8
    assert trial.report["max_equivalent_plastic_strain"] > .01
    p = problem.plastic_vector(state.plastic_states)
    assert max(abs(problem.reduced_residual(p, .1, parent)[0])) <= problem.tolerance


def test_search_projection_matches_independent_material_return():
    from elasticbem.constitutive_mc import MCParameters, integrate
    from elasticbem.elastoplastic import _elastic_strain
    from elasticbem.plastic_branch import projected_stress
    rng = np.random.default_rng(42)
    rows = np.vstack((rng.normal(size=(40, 4)), [[0, 0, 0, 0], [-1, -1, -1, 0],
                     [-1, -1, -4, 0], [-2, -2, 0, 0], [4, 4, 4, 0]]))
    angles = np.linspace(10, 45, len(rows))
    calculated = projected_stress(rows, np.sin(np.deg2rad(angles)))
    for row, angle, actual in zip(rows, angles, calculated, strict=True):
        m = MCParameters(E=10000, nu=.3, c=0, phi_deg=angle, psi_deg=0,
                         zero_psi_tension_apex=True)
        x, y, z, shear = row
        stress = np.array([[x, shear, 0], [shear, y, 0], [0, 0, z]])
        state = integrate(_elastic_strain(stress, m.elastic), m).state
        expected = state.stress[[0, 1, 2, 0], [0, 1, 2, 1]]
        np.testing.assert_allclose(actual, expected, atol=2e-11)


def test_static_fields_verify_all_vertices_and_detect_tampering(slope):
    from static_admissibility import check_static, replay_static
    result = check_static(slope)
    assert result["status"] == "STATIC_FIELDS_VERIFIED"
    assert result["global_safety_factor"] is None
    interval = result["static_factor_interval"]
    assert interval["analytical_upper"] == pytest.approx(2/np.sqrt(3))
    assert 1.15 < interval["feasible_trial"] < interval["analytical_upper"]
    assert interval["width"] <= .005
    assert {m["triangles"] for m in result["partitions"]} == {8, 12, 32, 48}
    copy = json.loads(json.dumps(result, allow_nan=False))
    assert all(row["passed"] for row in replay_static(slope, copy))
    for field in ("nodes_m", "connectivity", "compression_positive_xx_yy_xy_kPa"):
        changed = deepcopy(copy)
        data = changed["partitions"][-1][field]
        if field.endswith("kPa"):
            data[0][0][2] += 1
        else:
            data[0][0] += 1
        with pytest.raises(ValueError):
            replay_static(slope, changed)
    changed = deepcopy(copy)
    changed["partitions"].pop()
    with pytest.raises(ValueError):
        replay_static(slope, changed)
    with pytest.raises(ValueError):
        replay_static(dict(slope, source={"sha256": "e"*64}), copy)


def test_static_scope_and_failed_lp_do_not_publish_a_factor(slope, monkeypatch):
    import static_admissibility as static
    for other in (dict(slope, water=[[0., .1], [4., .1]]), dict(slope, kh=.1),
                  dict(slope, loads=[{"active": True}]),
                  dict(slope, layers=[dict(slope["layers"][0], cohesion=.01)])):
        with pytest.raises(ValueError):
            static.check_static(other)
    monkeypatch.setattr(static, "_field", lambda *args: None)
    unresolved = static.check_static(slope)
    assert unresolved["status"] == "UNRESOLVED_STATIC_CHECK"
    assert unresolved["static_factor_interval"] is None and unresolved["global_safety_factor"] is None


@pytest.mark.parametrize("vertices", [
    [[0., 0.], [3., 0.], [.4, 1.1]],
    [[4., 3.], [0., 1.], [2.027777777777778, 1.9444444444444444]],
])
def test_quadratic_kelvin_moments_against_adaptive_p2(vertices):
    from elasticbem.material import Material
    from elasticbem.plastic_integrals import source_fields, source_displacement
    from elasticbem.plastic_support import SupportCell
    from elasticbem.quadratic_ground import DIRECTIONS
    from elasticbem.quadratic_triangle import potentials, polynomial, basis
    cell = SupportCell(vertices)
    mat = Material(E=10000, nu=.3, state="plane_strain", dimension=2)
    weights = np.array([[1/3]*3, [.75, .1, .15], [.1, .12, .78]])
    x = np.vstack((weights@cell.vertices, [[3.4, .3]]))
    v = np.random.default_rng(91).normal(size=(6, 2))
    poly = polynomial(cell, np.einsum("kd,dij->kij", v, DIRECTIONS))
    np.testing.assert_allclose(poly.evaluate(x[:3]),
                               np.einsum("kd,dij->kij", basis(weights)@v, DIRECTIONS), atol=2e-12)
    u, stress = potentials(x, cell, mat, DIRECTIONS)
    expected = source_fields(x, cell, poly, mat, max_level=8)
    np.testing.assert_allclose(u@v.ravel(), expected.displacement, atol=1e-12)
    np.testing.assert_allclose(stress@v.ravel(), expected.stress, atol=1e-9)
    y = np.vstack((cell.vertices, (cell.vertices[1]+cell.vertices[0])/2))
    disp = potentials(y, cell, mat, DIRECTIONS, displacement_only=True)
    np.testing.assert_allclose(disp@v.ravel(), source_displacement(y, cell, poly, mat, max_level=8)[0],
                               atol=1e-12)
    with pytest.raises(ValueError, match="side limit"):
        potentials(y, cell, mat, DIRECTIONS)


def test_quadratic_probes_and_unsupported_inputs(slope):
    from elasticbem.quadratic_ground import QuadraticGround, fitting_sites, audit_sites
    train, audit_grid = fitting_sites(), audit_sites()
    assert len(train) == 106 and len(audit_grid) == 108
    assert np.min(np.linalg.norm(train[:, None]-audit_grid[None], axis=2)) > 1e-8
    assert min(train.min(), audit_grid.min()) > 0
    model = _stalled_mesh(slope, median=True)
    for name, value in (("c", 1), ("psi_deg", 2), ("nu", .1)):
        changed = deepcopy(model)
        changed["regions"][0]["material"][name] = value
        with pytest.raises(ValueError):
            QuadraticGround(changed)
    changed = deepcopy(model)
    changed["regions"][0]["body_patches"][0]["pressure"][0] = 1
    with pytest.raises(ValueError):
        QuadraticGround(changed)


def test_quadratic_four_cells_recompute_original_mc_and_holdouts(slope, tmp_path):
    import run_quadratic
    from elasticbem.precision import json_safe
    from elasticbem.quadratic_ground import QuadraticGround
    m = continuum_model(slope, factor=1.15, spacing=4/3, cell_area=8/2.25, cohesionless_area=8/2.25)
    assert len(m["regions"][0]["plastic_support"]) == 4
    point = [0.5208333333333333, 1.2083333333333333]
    previous = dict(strength_factor=1.15, accepted_state=dict(factors=m["load_steps"]),
                    spatial_audit=dict(worst=dict(point=point)))
    (tmp_path/"model.json").write_text(json.dumps(json_safe(m)), encoding="utf8")
    (tmp_path/"result.json").write_text(json.dumps(json_safe(previous)), encoding="utf8")
    result = run_quadratic.run(tmp_path, tmp_path/"recalculated")
    assert result["status"] == "SAMPLED_YIELD_PASSED"
    assert result["sampled_yield_passed"] and not result["sampled_flow_passed"]
    assert result["safety_factor_estimate"] is result["global_safety_factor"] is None
    stage, = result["stages"]
    assert stage["audit"]["samples"] == 433 and stage["audit"]["retained_count"] == 1
    assert stage["audit"]["maximum_normalized_yield_excess"] < .05
    assert stage["audit"]["maximum_flow_stress_difference_kPa"] > 0
    assert len(stage["steps"]) == 20 and stage["checks"]["relative_force_imbalance"] < 1e-7
    assert max(v["relative_stress_error"] for v in stage["steps"]) < 1e-8
    stored = json.loads((tmp_path/"recalculated"/"quadratic.json").read_bytes())["stages"][0]
    run_quadratic.check_saved_stage(stored, stage)
    stored["audit"]["maximum_flow_stress_difference_kPa"] = 0.
    with pytest.raises(ValueError, match="audit"):
        run_quadratic.check_saved_stage(stored, stage)
    # Rejected path metadata and a point on a cell interface must not disappear.
    previous["accepted_state"]["factors"] = [2.]
    (tmp_path/"result.json").write_text(json.dumps(previous), encoding="utf8")
    with pytest.raises(ValueError, match="inconsistent"):
        run_quadratic.inputs(tmp_path)
    with pytest.raises(ValueError, match="strictly inside"):
        QuadraticGround(m).check_points([[0., 0.]])


@pytest.mark.parametrize("nu", [.21, .30, .40, .48])
def test_local_free_term_against_kelvin_circle(nu):
    from elasticbem.integral_ground import free_terms
    from elasticbem.material import Material, gradients
    from elasticbem.quadratic_ground import DIRECTIONS
    mat = Material(E=10000, nu=nu, dimension=2)
    theta = np.arange(128)*2*np.pi/128
    normal = np.column_stack((np.cos(theta), np.sin(theta)))
    beta, alpha = free_terms(nu)
    for radius in (.004, 1.):
        du, _ = gradients(np.zeros(2), radius*normal, normal, mat, traction=False)
        for P, coefficient in zip((np.eye(2), *DIRECTIONS[:, :2, :2]), (beta, alpha, alpha)):
            grad = np.einsum("nijl,nj->il", du, normal@P)*(2*np.pi*radius/len(theta))
            induced = mat.stress((grad+grad.T)/2)[:2, :2]
            np.testing.assert_allclose(induced-P, -coefficient*P, atol=1e-13)


def test_integral_rule_tangent_and_apex():
    from elasticbem.integral_ground import IntegralGround, area_rule, local_update
    from elasticbem.constitutive_mc import MCParameters
    from elasticbem.quadratic_ground import audit_sites
    from elasticbem.quadratic_triangle import basis
    points, w = area_rule()
    assert w.min() > 0 and np.min(np.linalg.norm(points[:, None]-audit_sites(), axis=2)) > 1e-8
    np.testing.assert_allclose(w@basis(points), np.ones(6)/6, rtol=1e-13)
    # A zero-radius elastic point, a plastic face, and the tensile apex.
    raw = np.array([[.1, 0., 0.], [3., 4., -1.], [-2., 3., 4.]])
    source = np.array([[0., 0.], [1., .2], [.1, -.2]])
    old = np.zeros_like(raw)
    rng = np.random.default_rng(214)
    B = rng.normal(size=(3, 3, 5))
    X = rng.normal(size=(3, 2, 5))
    delta, J = local_update(raw, source, old, .5, .3, B, X)
    for col in range(5):
        def value(h):
            return local_update(raw+h*B[:, :, col], source+h*X[:, :, col], old, .5, .3)
        np.testing.assert_allclose(J[:, :, col], (value(1e-6)-value(-1e-6))/2e-6, atol=2e-9)
    np.testing.assert_allclose(raw[-1]+[-1., 1., 1.]*delta[-1], 0., atol=1e-14)
    p = object.__new__(IntegralGround)
    par = MCParameters(E=10000, nu=.3, c=0, phi_deg=30, zero_psi_tension_apex=True)
    p.mat = par.elastic
    result, states, _ = p.replay(raw, source, par, (None,)*3, [.25, 1., 2.])
    assert result["maximum_normalized_integral_residual"] < 1e-12
    assert all(h.step == 3 for h in states) and np.trace(states[-1].plastic_strain) > 0

    # A local return alone cannot certify an unrelated integral source.
    # Uniform shear above yield produces a nonzero mean plastic strain.
    from types import SimpleNamespace
    p.m, p.weights = 1, w
    p.elastic = np.tile([3., 4., -1.], (len(w), 1))
    p.stress_map = np.zeros((len(w), 3, 12))
    p.eigen_map = np.zeros((len(w), 2, 12))
    with pytest.raises(ValueError, match="Conservative"):
        p.check_integral(SimpleNamespace(coefficients=np.zeros(12)), par, None, None,
                         ((None,)*len(w), ()), [2.])


def test_integral_path_keeps_raw_audit_and_local_histories(slope, tmp_path):
    import run_quadratic
    from elasticbem.precision import json_safe
    model = continuum_model(slope, factor=1.15, spacing=4/3, cell_area=8/2.25, cohesionless_area=8/2.25)
    model["load_steps"] = [.5, 1., 2.]
    source = dict(strength_factor=1.15, initial_strength_factor=1.,
                  strength_path=[dict(fs=f) for f in [1.05, 1.1, 1.15]],
                  accepted_state=dict(factors=model["load_steps"]+[2.]*3),
                  spatial_audit=dict(worst=dict(point=[.5208333333333333, 1.2083333333333333])))
    (tmp_path/"model.json").write_text(json.dumps(json_safe(model)), encoding="utf8")
    (tmp_path/"result.json").write_text(json.dumps(source), encoding="utf8")
    out = tmp_path/"coupled"
    r = run_quadratic.run(tmp_path, out, integral_flow=True)
    assert r["status"] == "SAMPLED_INTEGRAL_FLOW_PASSED" and r["sampled_integral_flow_passed"]
    assert r["sampled_yield_passed"] and not r["sampled_flow_passed"] and len(r["joint_probes"]) > 0
    assert r["global_safety_factor"] is None and r["safety_factor_estimate"] is None
    assert len(r["stages"]) == 4
    for i, stage in enumerate(r["stages"]):
        audit = stage["audit"]
        assert audit["samples"] == 433 and audit["maximum_normalized_yield_excess"] <= .05
        assert audit["integral"]["fitting"]["maximum_cell_average_error_kPa"] <= 1e-8
        part = audit["integral"]["probes"]
        assert part["material_updates"] == 433*(1 if i else 3)
        assert part["maximum_normalized_flow_difference"] <= 1e-8
        assert part["maximum_normalized_integral_residual"] <= 1e-8
        assert part["maximum_projection_correction_kPa"] > 0
        rows = np.loadtxt(out/f"probes_{i+1:02}.csv", delimiter=",", skiprows=1)
        assert rows.shape == (433, 18) and np.max(rows[:, -3:]) <= 1e-8
    saved = json.loads((out/"quadratic.json").read_bytes())
    saved["stages"][0]["audit"]["integral"]["probes"]["maximum_projection_correction_kPa"] = 0.
    with pytest.raises(ValueError, match="audit"):
        run_quadratic.check_saved_stage(saved["stages"][0], r["stages"][0])
    with pytest.raises(ValueError, match="protocol"):
        run_quadratic.run(tmp_path, tmp_path/"wrong_method", out/"quadratic.json")
