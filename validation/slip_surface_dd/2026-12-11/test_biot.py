import numpy as np
import pytest

from elasticbem.biot import consolidate


def column(n=10, **extra):
    return dict(width=1., columns=1, layers=[dict(E=12000., nu=.25, k=1.e-6, cells=n,
                                                 thickness=2., **extra)], gamma_w=10.)


def test_terzaghi_step_load_and_mass_balance():
    H, M = 2., 14400.
    t = .2*H**2*10/(M*1e-6)
    result = consolidate(**column(16), history=[dict(time_s=0., load_kPa=72.)]+
                         [dict(time_s=i*t/80) for i in range(1, 81)]+[dict(time_s=t*1e7)])
    start, timed, final = [result["steps"][k] for k in (0, -2, -1)]
    np.testing.assert_allclose(start["excess_kPa"], 72., atol=2e-4)
    np.testing.assert_allclose(start["surface_settlement_m"], 0., atol=1e-9)
    z = np.pi*(np.arange(50)+.5)
    exact = 1.-(2/z**2*np.exp(-.2*z**2)).sum()
    assert timed["surface_settlement_m"][0]/.01 == pytest.approx(exact, abs=.004)
    assert final["surface_settlement_m"][0] == pytest.approx(.01, abs=2e-8)
    np.testing.assert_allclose(np.asarray(final["effective_xx_yy_xy_kPa"])[:, 1], 72., atol=2e-4)
    assert max(abs(s["cumulative_balance_error_m2"]) for s in result["steps"]) < 1e-9


def test_compressible_fluid_closed_boundaries_and_effective_stress():
    M, inv_M, alpha = 14400., .00002, .8
    r = consolidate(**column(3, alpha=alpha, inverse_M=inv_M), drained=[],
                    history=[dict(time_s=0., load_kPa=100.), dict(time_s=10000.), dict(time_s=20000., load_kPa=0.)])
    pressure = 100*alpha/(alpha**2+M*inv_M)
    for step in r["steps"][:2]:
        np.testing.assert_allclose(step["excess_kPa"], pressure, atol=2e-4)
        assert step["surface_settlement_m"][0] == pytest.approx(2*(100-alpha*pressure)/M, abs=5e-8)
    np.testing.assert_allclose(r["steps"][-1]["excess_kPa"], 0., atol=1e-6)


def test_unequal_loading_and_layered_flow():
    data = column(2)
    data["columns"] = 2
    data["layers"].append(dict(data["layers"][0], E=24000., k=1.e-7))
    out = consolidate(**data, history=[dict(time_s=0., load_kPa=[25, 50]), dict(time_s=500.),
                                     dict(time_s=1000., boundary_excess_kPa={"top": 3.})])
    assert out["diagnostics"]["unit_residual_max"] < 1e-8
    assert np.ptp(out["steps"][-1]["surface_settlement_m"]) > 0
    assert abs(out["steps"][-1]["cumulative_balance_error_m2"]) < 1e-10
    with pytest.raises(ValueError, match="100 hydraulic"):
        consolidate(**column(101), history=[dict(time_s=0)])
    with pytest.raises(ValueError, match="zero"):
        consolidate(**column(1), history=[dict(time_s=5)])
