import numpy as np
from elasticbem.frame_contact import solve_frame
from tools.exssas.frame_examples import retaining_wall, laterally_loaded_pile, tunnel_lining


def test_retaining_wall_static_resultants():
    case = retaining_wall()
    result = solve_frame(**{k: case[k] for k in ("nodes", "elements", "loads", "constraints", "contacts")})
    base = result["support_reactions_kN_kNm"][0]
    assert np.isfinite(result["displacements_m_rad"]).all()
    # resultant of a triangular pressure, H=qL/2 and M=qL^2/6
    assert abs(base[0] + 80.0) < 1e-5
    assert abs(base[2] + 40.*4**2/6) < 1e-6


def test_pile_springs_balance_lateral_force():
    case = laterally_loaded_pile()
    result = solve_frame(**{k: case[k] for k in ("nodes", "elements", "loads", "constraints", "contacts")})
    contacts = result["contacts"]
    assert {c["mode"] for c in contacts} == {"frictionless", "open"}
    support = sum(r[0] for r in result["support_reactions_kN_kNm"])
    assert abs(sum(c["normal_kN"]*d["normal"][0] for c, d in zip(contacts, case["contacts"])) - support - 20.0) < 1e-6


def test_tunnel_ring_is_symmetric_and_balanced():
    case = tunnel_lining()
    result = solve_frame(**{k: case[k] for k in ("nodes", "elements", "loads", "constraints", "contacts")})
    u = np.asarray(result["displacements_m_rad"])
    assert np.isfinite(u).all()
    assert abs(sum(r[0] for r in result["support_reactions_kN_kNm"])) < 1e-6
    assert np.ptp([c["normal_kN"] for c in result["contacts"]]) < 1e-7
    assert min(c["normal_kN"] for c in result["contacts"]) > 0.
    np.testing.assert_allclose(u[:4, :2], -u[4:, :2], atol=1e-10)
