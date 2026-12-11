"""Rigid translation and independent fields check the fallback tensor indices."""
import numpy as np
import elasticbem.interior_maps as maps
from elasticbem.material import Material
from elasticbem.meshes import Mesh
from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.elastoplastic import _elastic_strain


def test_relative_quadrature_preserves_rigid_reference_and_arbitrary_fields(monkeypatch):
    original=maps.gradients
    def stalled_world_quadrature(x,y,n,mat,**kwargs):
        u,t=original(x,y,n,mat,**kwargs)
        # Fault injection: world-coordinate refinement does not settle.
        # The relative-coordinate path must still reproduce the real field.
        if np.any(x):
            factor=1+1e-4*np.sin(len(y));u=u*factor;t=None if t is None else t*factor
        return u,t
    monkeypatch.setattr(maps,'gradients',stalled_world_quadrature)
    v=[[0,0],[2,0],[2,3],[0,3]];spec,_=polygon_region('box',v,[(['u','u'],[0,0])]*4,dict(E=10000,nu=.3),3)
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);mat=Material(E=10000,nu=.3,dimension=2);points=[[.6,.8]]
    mapping=maps.BoundaryStrainMap(points,mesh,mat,stress_tol=1e-5)
    assert any(x['method']=='de_relative' for x in mapping.reports[0]['elements'])
    np.testing.assert_allclose(mapping.apply(np.ones_like(mesh.x),np.zeros_like(mesh.x)),0,atol=1e-12)
    rng=np.random.default_rng(101);u=rng.normal(size=mesh.x.shape)*.01;t=rng.normal(size=mesh.x.shape)*10
    _,stress,reports=fields(points,mesh,mat,u,t,QuadraturePolicy(displacement_tol=1e-12,stress_tol=1e-7))
    assert reports[0]['converged']
    strain=_elastic_strain(stress,mat)[0]
    np.testing.assert_allclose(mapping.apply(u,t),[strain[0,0],strain[1,1],strain[0,1]],atol=1e-11)
