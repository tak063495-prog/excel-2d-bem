"""Overburden, effective stress, settlement and BEM equilibrium benchmarks."""
import numpy as np
import pytest
from elasticbem.ground_stages import construction, strip_profile


def deposit():
    return [dict(name="upper", thickness=2., gamma_t=18., gamma_sat=20., E=12000., nu=.25, K0=.5),
            dict(name="lower", thickness=3., gamma_t=19., gamma_sat=21., E=30000., nu=.3, K0=.65)]


def modulus(layer):
    nu = layer["nu"]
    return layer["E"]*(1-nu)/(1+nu)/(1-2*nu)


def test_weight_water_initial_balance_and_excavation():
    out = construction(deposit(), [dict(name="cut", excavation=1.),
                                   dict(name="backfill", fill_height=1, fill_gamma=18)],
                       water_depth=1., gamma_w=10.)
    start, cut, fill = out["stages"]
    assert start["surface_movement_m"] == 0
    base = start["profile"][-1]
    np.testing.assert_allclose(base["total_vertical_kPa"], [38, 101])
    np.testing.assert_allclose(base["water_kPa"], [10, 40])
    np.testing.assert_allclose(base["effective_vertical_kPa"], [28, 61])
    np.testing.assert_allclose(base["effective_horizontal_kPa"], np.array([28, 61])*.65)
    m1, m2 = map(modulus, deposit())
    assert cut["surface_increment_m"] == pytest.approx(-18*(1/m1+3/m2))
    assert fill["surface_movement_m"] == pytest.approx(0, abs=1e-14)
    assert fill["profile"][0]["depth_m"][0] == 1


def test_unload_reload_stiffness_and_drawdown():
    layers = deposit()[:1]
    layers[0]["Eur"] = 24000.
    m = modulus(layers[0])
    out = construction(layers, [dict(name="load", surcharge=60), dict(name="unload", surcharge=0),
                                dict(name="reload", surcharge=90)], water_depth=0)
    np.testing.assert_allclose([s["surface_movement_m"] for s in out["stages"]],
                               np.array([0, 60, 30, 90])*2/m)
    drained = construction(layers, [dict(name="drain", water_depth=2)], water_depth=0, gamma_w=10)
    assert drained["stages"][-1]["surface_increment_m"] == pytest.approx(16/m)
    with pytest.raises(ValueError, match="excavation"):
        construction(layers, [dict(name="inundated", excavation=1)], water_depth=0)


def test_bem_uniform_strip_matches_constrained_layered_column():
    layers = deposit()
    result = strip_profile(layers, 8., 2., [dict(left=-4., right=4., pressure=50)])
    expected = sum(50*s["thickness"]/modulus(s) for s in layers)
    np.testing.assert_allclose(result["settlement_m"], expected, atol=2e-7)
    assert result["reaction_kN_per_m"] == pytest.approx(400., abs=.005)
    assert result["normalized_imbalance"] < 1e-5


def test_bem_symmetric_footing_and_budget():
    strips = [dict(left=-1, right=1, pressure=50)]
    out = strip_profile(deposit(), 10, 1., strips)
    z = out["settlement_m"]
    np.testing.assert_allclose(z, z[::-1], atol=2e-7)
    assert max(z) > 0 and out["differential_m"] > .001
    assert out["normalized_imbalance"] < .01
    with pytest.raises(ValueError, match="budget"):
        strip_profile(deposit(), 10, .0001, strips)

def test_logarithmic_halfplane_exact_edge_and_datum_shift():
    from elasticbem.ground_stages import halfplane_profile
    strips = [dict(left=-1., right=1., pressure=50.)]
    a = halfplane_profile(10000., .25, strips, [-1., 0., 1., 4.], 1.)
    b = halfplane_profile(10000., .25, strips, [-1., 0., 1., 4.], 4.)
    centre = 4*(1-.25**2)*50*np.log(2)/(np.pi*10000.)
    np.testing.assert_allclose(a["relative_settlement_m"][:3], [0., centre, 0.], atol=1e-12)
    assert a["differential_m"] == pytest.approx(b["differential_m"])
    assert b["relative_settlement_m"][-1] == pytest.approx(0., abs=1e-14)
