"""Flat shell membrane, bending and 3D boundary transfer benchmarks."""
import numpy as np
import pytest

from generate_examples import region
from elasticbem.plate import solve_shell, _facet


def test_free_element_rigid_modes_and_membrane_patch():
    points = np.array([[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.]])
    E, nu, h = 30e6, .2, .1
    k, _, _, recover = _facet(points, E, nu, h)
    for axis in np.eye(3):
        rigid = np.column_stack([np.cross(axis, points), np.tile(axis, (4, 1))]).ravel()
        np.testing.assert_allclose(k @ rigid, 0., atol=1e-8)
    assert sum(np.linalg.eigvalsh(k) < 1e-7) == 6
    u = np.zeros((4, 6))
    u[:, 0] = points[:, 0]*.001
    u[:, 1] = -nu*points[:, 1]*.001
    np.testing.assert_allclose(recover @ u.ravel(), [3000, 0, 0, 0, 0, 0, 0, 0], atol=1e-9)
    u *= 0.
    u[:, 2] = .5*points[:, 0]**2
    u[:, 4] = -points[:, 0]
    D = E*h**3/(12*(1-nu**2))
    np.testing.assert_allclose(recover @ u.ravel(), [0, 0, 0, -D, -nu*D, 0, 0, 0], atol=1e-8)


def test_bending_cantilever_and_invalid_facet():
    p = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    spec = dict(nodes=[0, 1, 2, 3], E=12e6, nu=0., thickness=.1)
    out = solve_shell(p, [spec], loads=[dict(node=i, values=[0, 0, 0, 0, -5, 0]) for i in (1, 2)],
                      supports=[dict(node=i, fixed=list(range(6))) for i in (0, 3)])
    np.testing.assert_allclose(np.array(out["displacements_m_rad"])[[1, 2], 2], .005, atol=1e-9)
    p[2][2] = .2
    with pytest.raises(ValueError, match="rectangles"):
        solve_shell(p, [spec])


def test_shell_plate_transfers_full_pressure_into_bem_patches():
    block, faces = region("block", 3, n=2, order=0)
    block["boundary_conditions"] = [dict(elements=faces[4], type=["u"]*3, values=[0.]*3)]
    solid = dict(dimension=3, regions=[block], solver=dict(backend="dense"),
                 integration=dict(boundary_order=8, boundary_de_level=1, self_order=16))
    nodes = [[.25, .25, 1.], [.75, .25, 1.], [.75, .75, 1.], [.25, .75, 1.]]
    patches = []
    for i, p in enumerate(nodes):
        idx = [e for e in faces[5] if np.linalg.norm(
            np.mean(np.asarray(block["vertices"])[block["elements"][e]], axis=0)-p) < .2]
        assert len(idx) == 2
        patches.append(dict(node=i, region="block", elements=idx))
    facets = [dict(nodes=[0, 1, 2, 3], E=25e6, nu=.25, thickness=.12, pressure=-100.)]
    out = solve_shell(nodes, facets, solid=solid, patches=patches)
    np.testing.assert_allclose(np.sum(out["forces_on_solid_kN"], axis=0), [0., 0., -25.], atol=1e-7)
    assert max(np.array(out["displacements_m_rad"])[:, 2]) < 0.
    assert out["solid"]["max_unit_residual"] < 1e-9
    assert out["compatibility_error_m"] < 1e-10
    patches[1]["elements"] = patches[0]["elements"]
    with pytest.raises(ValueError, match="distinct"):
        solve_shell(nodes, facets, solid=solid, patches=patches)
