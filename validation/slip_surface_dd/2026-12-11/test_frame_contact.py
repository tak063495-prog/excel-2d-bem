"""Independent mechanics and consistency checks for beam / soil interaction."""
import numpy as np
import pytest
from elasticbem.frame_contact import solve_frame
from elasticbem.ground_stages import surface_flexibility, strip_profile


def beam(n=2):
    return dict(nodes=[[i, 0] for i in range(n)],
                elements=[dict(a=i, b=i+1, EA=2e6, EI=3000.) for i in range(n-1)])


def test_cantilever_distributed_load_matches_integrated_solution():
    model = beam(3)
    for e in model["elements"]:
        e["distributed"] = [0., 10.]
    result = solve_frame(**model, constraints=[dict(node=0, ux=0, uy=0, rotation=0)])
    np.testing.assert_allclose(result["support_reactions_kN_kNm"][0], [0, -20, -20], atol=1e-9)
    np.testing.assert_allclose(result["displacements_m_rad"][-1],
                               [0., 10*2**4/(8*3000), 10*2**3/(6*3000)], atol=1e-10)
    np.testing.assert_allclose(result["member_end_actions_NVM"][0][0], [0, -20, -20], atol=1e-9)


def test_compression_only_gap_reclosure_and_uplift():
    data = beam(3)
    contacts = [dict(node=i, kn=10000, gap=.005 if i == 1 else 0.) for i in range(3)]
    data.update(constraints=[dict(node=0, ux=0.)], contacts=contacts)
    result = solve_frame(**data, loads=[dict(node=1, Fy=20.)])
    assert [c["mode"] for c in result["contacts"]] == ["frictionless", "open", "frictionless"]
    np.testing.assert_allclose([c["normal_kN"] for c in result["contacts"]], [10, 0, 10], atol=1e-9)
    result = solve_frame(**data, loads=[dict(node=1, Fy=200.)])
    assert result["contacts"][1]["normal_kN"] > 0
    contacts[1]["gap"] = 0.
    result = solve_frame(**data, loads=[dict(node=0, Fy=80.), dict(node=1, Fy=5.)])
    assert result["contacts"][-1]["mode"] == "open"
    assert result["contacts"][-1]["opening_m"] > 0
    np.testing.assert_allclose([c["normal_kN"] for c in result["contacts"]], [80, 5, 0], atol=1e-7)
    with pytest.raises(ArithmeticError):
        solve_frame(**data, loads=[dict(node=0, Fy=-30.)])


@pytest.mark.parametrize("ux, expected, mode", [(.0003, 3, "stick"), (.005, 5, "slip+"), (-.005, -5, "slip-")])
def test_signed_coulomb_boundary_and_prescribed_movement(ux, expected, mode):
    data = beam()
    result = solve_frame(**data, constraints=[dict(node=i, ux=ux, uy=.001, rotation=0.) for i in range(2)],
                         contacts=[dict(node=0, kn=1e4, kt=1e4, mu=.5)])
    c = result["contacts"][0]
    assert c["mode"] == mode
    assert c["normal_kN"] == pytest.approx(10.)
    assert c["tangent_kN"] == pytest.approx(expected)
    assert abs(c["tangent_kN"]) <= .5*c["normal_kN"]+1e-10


def soil():
    layers = [dict(E=15000., nu=.3, thickness=2., K0=.5, gamma_t=18, gamma_sat=20),
              dict(E=40000., nu=.25, thickness=2., K0=.6, gamma_t=19, gamma_sat=21)]
    return dict(layers=layers, width=8., spacing=1., edges=[-1.5, -.5, .5, 1.5])


def test_panel_averages_match_independent_bem_strip_solution():
    model = soil()
    C, report = surface_flexibility([-1., 0., 1.], **model)
    assert report["max_unit_residual"] < 1e-9
    assert report["relative_reciprocity_defect"] < .025
    model.pop("edges")
    pressures = [25, 40, 25]
    strips = [dict(left=x-.5, right=x+.5, pressure=q) for x, q in zip([-1, 0, 1], pressures)]
    solution = strip_profile(**model, strips=strips)
    x, w = np.asarray(solution["x_m"]), np.asarray(solution["settlement_m"])
    mean = [w[(x > i-.5) & (x < i+.5)] @ [3/8, 1/4, 3/8] for i in [-1, 0, 1]]
    np.testing.assert_allclose(C[::2, ::2] @ pressures, mean, atol=1e-9)


def test_frame_on_layered_bem_and_invalid_coupling():
    data = beam(3)
    data.update(nodes=[[-1., 0.], [0., 0.], [1., 0.]], soil=soil(),
                loads=[dict(node=1, Fy=100.)], constraints=[dict(node=1, ux=0.)],
                contacts=[dict(node=i, mu=.4) for i in range(3)])
    result = solve_frame(**data)
    forces = np.array([c["normal_kN"] for c in result["contacts"]])
    assert min(forces) > 0
    np.testing.assert_allclose(forces, forces[::-1], atol=1e-6)
    assert forces.sum() == pytest.approx(100.)
    assert result["max_equilibrium_error"] < 1e-7
    data["soil"]["edges"][-1] = 1.6
    with pytest.raises(ValueError, match="midpoints"):
        solve_frame(**data)
