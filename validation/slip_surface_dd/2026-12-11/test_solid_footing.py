"""Dry contact with both elastic solids represented by boundary elements."""
import numpy as np
import pytest
from elasticbem.footing import solve_footing, compare_footing


def sample():
    return dict(layers=[dict(E=12000, nu=.25, thickness=2, K0=.5, gamma_t=18, gamma_sat=20),
                        dict(E=30000, nu=.3, thickness=4, K0=.65, gamma_t=19, gamma_sat=21)],
                width=12., spacing=1., edges=[-1.5, -.5, .5, 1.5], pressure=[40, 60, 40],
                height=.6, E=25e6, nu=.2, points={"footing": [[0., .3]], "soil_1": [[0., -1.]]})


def test_solid_footing_bonded_and_closed_contact_agree_under_symmetric_loading():
    data = sample()
    bonded = solve_footing(**data)
    comparison = compare_footing(**data, interface="coulomb", mu=.45)
    dry = comparison["solid"]
    for r in [bonded, dry]:
        assert r["method"] == "BEM-BEM"
        assert r["solver"]["converged"] and r["normalized_imbalance"] < 1e-7
        assert abs(r["moment_imbalance_kNm_per_m"]) < 1e-6
        p = np.array(r["base"]["pressure_kPa"])
        np.testing.assert_allclose(p, p[::-1], atol=1e-5)
        assert min(p) > 0.
        assert r["interior"]["footing"]["stress_kPa"][0][1][1] < 0.
    assert max(abs(np.asarray(dry["base"]["opening_m"]))) < 1e-9
    assert dry["mean_settlement_m"] == pytest.approx(bonded["mean_settlement_m"], rel=1e-6)
    assert comparison["frame_ground_force_kN_per_m"] == pytest.approx(140)
    assert abs(comparison["difference_frame_minus_solid_m"]) < .001


def test_eccentric_pressure_opens_the_unloaded_edge_without_fictitious_tension():
    data = sample()
    data["pressure"] = [0., 0., 140.]
    r = solve_footing(**data, interface="coulomb", mu=.45)
    p, t, g = [np.asarray(r["base"][k]) for k in ("pressure_kPa", "shear_on_footing_kPa", "opening_m")]
    assert r["solver"]["open_nodes"] > 0 and g[0] > .001
    assert min(p) >= -1e-6 and min(g) >= -1e-10
    assert np.max(abs(g*p)) < 1e-7 and np.max(abs(t)-.45*p) < 1e-5
    assert r["reaction_kN_per_m"] == pytest.approx(140, abs=1e-5)
    assert abs(r["moment_imbalance_kNm_per_m"]) < 1e-5
    with pytest.raises(ValueError, match="Positive friction"):
        solve_footing(**data, interface="coulomb", mu=0.)

def test_no_fictitious_equilibrium_beyond_friction_capacity():
    with pytest.raises(ValueError, match="friction capacity"):
        solve_footing(**sample(), interface="coulomb", mu=.1, shear=[20, 20, 20])
