import numpy as np
import pytest

from elasticbem.meshes import Mesh
from elasticbem.model import solve_model


def square_with_hole(offset=(0.0, 0.0), shuffled=False):
    ox, oy = offset
    vertices = np.array([[ox,oy],[ox+4,oy],[ox+4,oy+4],[ox,oy+4],
                         [ox+1,oy+1],[ox+1,oy+3],[ox+3,oy+3],[ox+3,oy+1]], float)
    elements = np.array([[0,1],[1,2],[2,3],[3,0],
                         [4,5],[5,6],[6,7],[7,4]], int)
    if shuffled:
        elements = elements[[6,1,4,0,7,3,5,2]]
    return vertices, elements


def test_opening_winding_and_recentered_geometry():
    v, e = square_with_hole((10**9, -10**9), shuffled=True)
    mesh = Mesh(v, e, 2, 0)
    assert mesh.inside([10**9 + .5, -10**9 + .5])
    assert not mesh.inside([10**9 + 2, -10**9 + 2])
    assert not mesh.inside([10**9 + 5, -10**9 + 2])
    assert mesh.recentered().inside([.5, .5])


def test_affine_patch_with_opening_solves_and_preserves_boundary_values():
    v, e = square_with_hole()
    mid = v[e].mean(axis=1)
    e = np.column_stack((e[:, 0], np.arange(len(v), len(v)+len(e)), e[:, 1]))
    v = np.vstack((v, mid))
    mesh = Mesh(v, e, 2, 2)
    eps = np.array([[2e-4, 1e-4], [-3e-4, 4e-4]])
    bcs = []
    for i in range(mesh.ne):
        nodes = mesh.x[3*i:3*i+3]
        vals = (nodes @ eps.T).tolist()
        bcs.append(dict(elements=[i], type=['u','u'], values=vals))
    model = dict(dimension=2, state='plane_strain', regions=[dict(
        name='plate', vertices=v.tolist(), elements=e.tolist(),
        material=dict(E=10000., nu=.3), element_order=2, boundary_conditions=bcs)],
        solver=dict(backend='dense'))
    regions, u, t, report = solve_model(model)
    assert report['converged'], report
    np.testing.assert_allclose(u[0], mesh.x @ eps.T, atol=2e-10)
    strain = (eps + eps.T)/2
    stress = 10000/1.3 * (strain + .3/.4*np.trace(strain)*np.eye(2))
    np.testing.assert_allclose(t[0], mesh.normal @ stress, atol=1e-4)
    from elasticbem.precision import fields
    from elasticbem.structure import analyze
    disps, sigma, checks = fields([[.5, 2], [2, 2]], mesh, regions[0]["mat"], u[0], t[0])
    assert checks[0]["converged"] and not checks[1]["value_available"]
    np.testing.assert_allclose(sigma[0, :2, :2], stress, atol=1e-4)
    np.testing.assert_allclose(disps[0], eps @ [.5, 2], atol=1e-8)
    with pytest.raises(ValueError, match="inside"):
        analyze(model, {"L": {"displacement": 1}},
                sections={"plate": [dict(start=[.5, 2], end=[3.5, 2])]})


@pytest.mark.parametrize('vertices,elements', [
    ([[0,0],[4,0],[4,4],[0,4],[5,1],[6,1],[6,2],[5,2]],
     [[0,1],[1,2],[2,3],[3,0],[4,7],[7,6],[6,5],[5,4]]),  # outside hole
    ([[0,0],[4,0],[4,4],[0,4],[1,1],[1,3],[3,3],[3,1],[1.5,1.5],[2.5,1.5],[2.5,2.5],[1.5,2.5]],
     [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[8,11],[11,10],[10,9],[9,8]]),  # nested
])
def test_invalid_hole_placement_rejected(vertices, elements):
    with pytest.raises(ValueError):
        Mesh(vertices, elements, 2, 0)


def test_touching_and_crossing_loops_rejected():
    touching_v = [[0,0],[4,0],[4,4],[0,4],[0,1],[1,1],[1,2],[0,2]]
    touching_e = [[0,1],[1,2],[2,3],[3,0],[4,7],[7,6],[6,5],[5,4]]
    with pytest.raises(ValueError):
        Mesh(touching_v, touching_e, 2, 0)
    crossing_v = [[0,0],[4,0],[4,4],[0,4],[1,-1],[3,-1],[3,1],[1,1]]
    crossing_e = [[0,1],[1,2],[2,3],[3,0],[4,7],[7,6],[6,5],[5,4]]
    with pytest.raises(ValueError):
        Mesh(crossing_v, crossing_e, 2, 0)


def test_reversed_outer_orientation_rejected():
    v, e = square_with_hole()
    reversed_outer = e.copy()
    reversed_outer[:4] = reversed_outer[:4, ::-1]
    with pytest.raises(ValueError, match='counterclockwise'):
        Mesh(v, reversed_outer, 2, 0)

def test_disjoint_openings_and_point_contact():
    v, e = square_with_hole()
    extra = np.array([[.2, .2], [.2, .6], [.6, .6], [.6, .2]])
    edges = np.vstack([e, e[4:]+4])
    mesh = Mesh(np.vstack([v, extra]), edges, 2, 0)
    assert not mesh.inside([.4, .4]) and not mesh.inside([2., 2.])
    assert mesh.inside([.8, .8])
    extra[0] = [0., .2]
    with pytest.raises(ValueError, match="touch"):
        Mesh(np.vstack([v, extra]), edges, 2, 0)
    mid = v[e].mean(axis=1)
    mid[0, 1] = -.1
    q = np.column_stack((e[:, 0], np.arange(8, 16), e[:, 1]))
    with pytest.raises(ValueError, match="Curved"):
        Mesh(np.vstack([v, mid]), q, 2, 2)
