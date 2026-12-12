"""Independent analytical patches for load combinations and section resultants."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"source"/"elastic_bem_unified"))
from elasticbem.structure import analyze, equivalent


def square(state="plane_stress"):
    v = [[0, 0], [.5, 0], [1, 0], [1, .5], [1, 1], [.5, 1], [0, 1], [0, .5]]
    region = dict(name="A", vertices=v, elements=[[i, i+1, (i+2) % 8] for i in range(0, 8, 2)],
                  material=dict(E=30000, nu=.25), interior_points=[[.5, .5]],
                  boundary_conditions=[
                      dict(elements=[0], type=["t", "u"], values=[0, 0]),
                      dict(elements=[1], type=["t", "t"], values=[100, 0]),
                      dict(elements=[2], type=["t", "t"], values=[0, 0]),
                      dict(elements=[3], type=["u", "t"], values=[0, 0])])
    return dict(dimension=2, state=state, element_order=2, regions=[region],
                solver=dict(backend="dense"), linear_solver=dict(rtol=1e-11))


def test_thermal_expansion_and_combination_section():
    m = square()
    data = analyze(m, dict(L=dict(traction=1), T=dict(thermal_strain=.001)),
                   dict(ULS=dict(L=-1.25, T=.5)),
                   dict(A=[dict(start=[.5, .1], end=[.5, .9], order=3)]))
    thermal = data["T"]["regions"]["A"]["interior"]
    np.testing.assert_allclose(thermal["u_m"], [[.0005, .0005]], atol=2e-8)
    np.testing.assert_allclose(thermal["stress_kPa"], 0, atol=.001)
    uls = data["ULS"]["regions"]["A"]
    s = uls["sections"][0]
    np.testing.assert_allclose([s["N_kN_per_m"], s["V_kN_per_m"], s["M_kNm_per_m"]],
                               [-100, 0, 0], atol=.002)
    np.testing.assert_allclose(s["absolute_order_difference_NVM"], 0, atol=.002)
    np.testing.assert_allclose(uls["interior"]["von_mises_kPa"], 125, atol=.001)
    np.testing.assert_allclose(uls["interior"]["max_shear_kPa"], 62.5, atol=.001)
    assert m["regions"][0]["boundary_conditions"][1]["values"] == [100, 0]


def test_fully_restrained_plane_strain_heating():
    m = square("plane_strain")
    m["regions"][0]["boundary_conditions"] = [
        dict(elements=[0, 1, 2, 3], type=["u", "u"], values=[0, 0])]
    result = analyze(m, {"T": {"thermal_strain": .001}})["T"]["regions"]["A"]
    np.testing.assert_allclose(result["interior"]["stress_kPa"][0], -60*np.eye(3), atol=1e-10)
    np.testing.assert_allclose(result["t_kPa"][:3], [[0, 60]]*3, atol=1e-10)
    np.testing.assert_allclose(result["interior"]["von_mises_kPa"], 0)


def test_load_validation_and_cut_geometry():
    with pytest.raises(ValueError, match="combination"):
        analyze(square(), {"L": {}}, {"U": {"typo": 1}})
    with pytest.raises(ValueError, match="component"):
        analyze(square(), {"L": {"force": 1}})
    with pytest.raises(ValueError, match="inside"):
        analyze(square(), {"L": {"traction": 1}},
                sections={"A": [dict(start=[-.1, .5], end=[1.1, .5])]})
    with pytest.raises(ValueError, match="symmetric"):
        equivalent(np.triu(np.ones((3, 3))))


def test_signed_gravity_keeps_material_weight_nonnegative():
    m = square()
    m["regions"][0]["material"]["gamma"] = 18
    data = analyze(m, {"G": {"gravity": 1}}, {"R": {"G": -2}})
    a, b = [np.array(data[k]["regions"]["A"]["t_kPa"]) for k in ("G", "R")]
    assert np.max(abs(a)) > 8
    np.testing.assert_allclose(b, -2*a, atol=1e-6)
