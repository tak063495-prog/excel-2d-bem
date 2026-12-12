"""Control, independent replay, and path-search checks on small reproducible cases."""
from pathlib import Path
import sys

import numpy as np
import pytest
from elasticbem.elastoplastic import NonlinearError
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.slip_surface_dd.search import SlipGraph
from test_prescribed_plastic import model

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/exssas"))
from run_srm import advance_strength, assess_spatial


def test_fixed_load_retries_keep_last_accepted_factor_and_budget():
    accepted, rejected = [1.0], []

    def attempt(fs):
        if fs - accepted[-1] > .07:
            raise NonlinearError("NONLINEAR_LIMIT", "try a shorter step")
        accepted.append(fs)

    passing = advance_strength(1., 1.3, .005, .2, attempt,
                               on_reject=lambda lo, hi, exc: rejected.append((lo, hi)))
    assert rejected[0] == (1., 1.2)
    assert 1.295 <= passing < 1.3 and passing == accepted[-1]
    assert all(b > a for a, b in zip(accepted, accepted[1:]))
    assert all(hi > lo and lo in accepted for lo, hi in rejected)
    with pytest.raises(RuntimeError, match="budget"):
        advance_strength(1., 1.5, .005, .05, lambda fs: None,
                         on_reject=lambda *args: None, max_trials=2)


@pytest.mark.parametrize("code,count", [("NONLINEAR_LIMIT", 4), ("PHYSICAL_RESIDUAL", 1)])
def test_unresolved_step_is_never_a_collapse_bracket(code, count):
    rejects = []

    def fail(fs):
        raise NonlinearError(code, "no admissible trial")

    with pytest.raises(NonlinearError):
        advance_strength(1., 1.5, .005, .08, fail, min_step=.01,
                         on_reject=lambda lo, hi, exc: rejects.append(hi))
    assert len(rejects) == count
    with pytest.raises(ValueError):
        advance_strength(1., 1.5, .005, .08, fail, min_step=0, on_reject=None)


def test_offcentre_replay_of_confined_gravity_column():
    # Exact oedometric stress is linear in height. A high cohesion keeps it elastic.
    v = [[0., 0.], [1., 0.], [1., 2.], [0., 2.]]
    conditions = [(["t", "u"], [0, 0]), (["u", "t"], [0, 0]),
                  (["t", "t"], [0, -5]), (["u", "t"], [0, 0])]
    m = model(v, conditions, [v], gamma=10.)
    problem = PrescribedPlasticProblem(m)
    with pytest.raises(ValueError, match="full load"):
        assess_spatial(problem, problem.initial_state(), .01)
    regions, _, _, _ = problem.solve_path(m["load_steps"])
    state = regions[0]["coupled_history"]
    before = state.fingerprint()
    report = assess_spatial(problem, state, .01)
    assert report["passed"] and report["offcentre_samples"] == 8
    assert report["maximum_normalized_yield_excess"] == 0
    assert state.fingerprint() == before


def segment_stress(graph, shear, compression):
    shear = np.asarray(shear)
    tang, norm = graph.tangents, graph.normals
    matrix = -(tang[:, :, None] * norm[:, None, :] + norm[:, :, None] * tang[:, None, :])
    matrix = matrix * shear[:, None, None] - np.eye(2) * compression
    if graph.sample_edge is not None:
        matrix = matrix[graph.sample_edge]
    return np.broadcast_to(matrix[:, None], graph.samples.shape[:2] + (2, 2))


@pytest.mark.parametrize("spacing", [None, .19])
def test_layered_bidirectional_slip_matches_enumeration_with_partial_pressure(spacing):
    graph = SlipGraph([[0, 0], [1, 0], [1, -1], [2, 0]],
                      [[0, 1], [1, 3], [0, 2], [2, 3]], [0], [3],
                      sample_spacing=spacing)
    shear = np.array([4., -1., -5., 2.])
    c = np.array([1., 2., 3., 0.])
    mu = np.array([.3, .5, 0., .2])
    water = np.array([5., 12., 0., 1.])
    stress = segment_stress(graph, shear, 10.)
    paths = graph.search_directions(stress, c, mu, pore_pressure=water)
    assert set(paths) == {1, -1}
    resistance = (c + mu * np.maximum(0., 10. - water)) * graph.lengths
    for direction, ids, nodes in [(1, [0, 1], (0, 1, 3)), (-1, [2, 3], (0, 2, 3))]:
        expected = resistance[ids].sum() / (direction * graph.lengths[ids] @ shear[ids])
        assert paths[direction].nodes == nodes
        assert paths[direction].ratio == pytest.approx(expected)
    with pytest.raises(ValueError):
        graph.minimize(stress, c, mu, pore_pressure=[0, -1, 2, 3])


def test_samples_cohesionless_tie_and_no_driving():
    g = SlipGraph([[0, 0], [1, 0], [1, -1], [2, 0]],
                  [[0, 1], [1, 3], [0, 2], [2, 3]], [0], [3])
    s = segment_stress(g, [0, 0, 4, 4], 10.)
    assert g.minimize(s, 0., 0.).ratio == 0.
    assert g.minimize(s, [0., 0., 2., 2.], 0.).ratio == pytest.approx(.5)
    assert g.search_directions(np.zeros_like(s), 0., .5) == {}
    water = np.full(g.weights.shape, 10.)
    water[:, 1] = 4.
    out = g.minimize(s, 0., .5, pore_pressure=water)
    assert out.ratio == pytest.approx(3 * (4/9) / 4)
    with pytest.raises(ValueError):
        g.minimize(s, 0, .5, pore_pressure=np.zeros((3, 3)))


def test_progressive_strength_uses_committed_history_and_replays_constitutive_law():
    from copy import deepcopy
    import math
    from elasticbem.constitutive_mc import MCParameters, integrate
    from elasticbem.meshes import Mesh
    from elasticbem.strength_transition import prepare

    v = [[0, 0], [1, 0], [1, 1], [0, 1]]
    m = model(v, [(["u", "u"], [0, 0])] * 4, [v], c=10)
    mesh = Mesh(m["regions"][0]["vertices"], m["regions"][0]["elements"], 2, 2)
    eps = np.diag([-.001, .001])
    m["regions"][0]["boundary_conditions"] = [
        dict(elements=[i], type=["u", "u"], values=(mesh.x[3*i:3*i+3] @ eps.T).tolist())
        for i in range(mesh.ne)]
    problem = PrescribedPlasticProblem(m)
    regions, _, _, _ = problem.solve_path(m["load_steps"])
    state = regions[0]["coupled_history"]
    factors = []

    def attempt(fs):
        nonlocal problem, state
        weakened = deepcopy(m)
        phi = math.degrees(math.atan(math.tan(math.radians(30.)) / fs))
        weakened["regions"][0]["material"].update(c=10. / fs, phi_deg=phi)
        candidate, seed, transition = prepare(problem, state, weakened)
        trial = candidate.trial(2., seed)
        accepted = candidate.commit(seed, trial)
        params = MCParameters(E=10000, nu=.3, c=10. / fs, phi_deg=phi, zero_psi_tension_apex=True)
        independent = integrate(eps, params, state.plastic_states[0], "plane_strain")
        np.testing.assert_allclose(accepted.plastic_states[0].stress, independent.state.stress, atol=1e-7)
        assert transition["load_unchanged"] and transition["elastic_matrices_reused"]
        problem, state = candidate, accepted
        factors.append(fs)

    end = advance_strength(1., 1.4, .01, .1, attempt,
                           on_reject=lambda *args: pytest.fail("unexpected nonlinear failure"))
    assert len(factors) == 4 and end == pytest.approx(1.395)
    assert problem.restore(state.to_dict()).fingerprint() == state.fingerprint()


@pytest.mark.parametrize("limit,passed", [(.01, False), (.10, True)])
def test_srm_cli_withholds_coarse_slope_estimate_when_spatial_limit_fails(
        tmp_path, monkeypatch, limit, passed):
    """Exercise the numerical path end to end, replacing only workbook parsing."""
    import json
    from exssas_ground import audit_geometry
    import run_srm

    slope = dict(kh=0, gamma_water=10, ground=[[0, 1], [4, 3]],
                 water=[[0, -1], [4, -1]], loads=[], source={"sha256": "a" * 64},
                 layers=[dict(id=1, polygon=[[0, 0], [4, 0], [4, 3], [0, 1], [0, 0]],
                              cohesion=0, phi=30, gamma_t=18, gamma_sat=20)])
    slope["audit"] = audit_geometry(slope)
    monkeypatch.setattr(run_srm, "read_ground", lambda path: slope)
    folder = tmp_path / "slope"
    monkeypatch.setattr(sys, "argv", ["run_srm.py", "fixture", "--out", str(folder),
        "--spacing", "2", "--cell-area", "8", "--cohesionless-cell-area", "8",
        "--surface-layer", "--step", ".08", "--spatial-limit", str(limit),
        "--max-strength-trials", "8"])
    run_srm.main()
    report = json.loads((folder/"result.json").read_text(encoding="utf-8"))
    assert report["accepted_state"]["factors"][-1] == 2
    assert len(report["strength_path"]) == 2
    audit = report["spatial_audit"]
    assert audit["passed"] is passed and .01 < audit["maximum_normalized_yield_excess"] < .10
    assert report["global_safety_factor"] is None
    if passed:
        assert report["status"] == "CONVERGED_SRM_ESTIMATE"
        assert report["safety_factor_estimate"] > 1
        assert report["safety_factor_interval"]["qualified"] is False
    else:
        assert report["status"] == "UNRESOLVED_SPATIAL_VALIDATION"
        assert report["safety_factor_estimate"] is None
        assert "safety_factor_interval" not in report
