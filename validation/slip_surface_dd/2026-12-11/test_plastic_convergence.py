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
        "--spatial-limit", ".05", "--adaptive-cells"])
    run_srm.main()
    study = json.loads((folder/"study.json").read_bytes())
    assert study["status"] == "UNRESOLVED_MESH_STUDY" and study["safety_factor_estimate"] is None
    assert len(study["levels"]) == 2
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


def test_failed_auxiliary_path_never_commits_a_partial_state(slope):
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
