import numpy as np
import pytest
from elasticbem.material import Material,kernels,gradients
from elasticbem.analytic_sources2d import constant_body_fields,gravity_boundary
from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.meshes import Mesh


def test_constant_body_derivative_matches_independent_volume_gauss_outside_source():
    from numpy.polynomial.legendre import leggauss
    mat=Material(E=10000,nu=.3,dimension=2);v=np.array([[0,0],[2,0],[2,3],[0,3]])
    force=np.array([2.,-10.]);points=np.array([[3.,1.],[1.,4.]])
    z,w=leggauss(48);x,y=np.meshgrid(z+1,1.5*(z+1),indexing='ij');source=np.c_[x.ravel(),y.ravel()];weight=(w[:,None]*w[None,:]*1.5).ravel()
    answer=constant_body_fields(points,v,mat,force)
    for k,p in enumerate(points):
        U,_=kernels(p[None],source,mat,traction=False);du,_=gradients(p,source,np.zeros_like(source),mat,traction=False)
        np.testing.assert_allclose(answer.displacement[k],np.einsum('q,qij,j->i',weight,U[0],force),atol=1e-13)
        np.testing.assert_allclose(answer.gradient[k],np.einsum('q,qijl,j->il',weight,du,force),atol=1e-13)


def test_body_potential_is_additive_inside_and_on_partition_trace():
    mat=Material(E=10000,nu=.3,dimension=2);force=[0,-10]
    points=np.array([[.4,.8],[1.,1.],[1.6,2.5]])
    full=constant_body_fields(points,[[0,0],[2,0],[2,3],[0,3]],mat,force)
    left=constant_body_fields(points,[[0,0],[1,0],[1,3],[0,3]],mat,force)
    right=constant_body_fields(points,[[1,0],[2,0],[2,3],[1,3]],mat,force)
    np.testing.assert_allclose(left.displacement+right.displacement,full.displacement,atol=1e-13)
    np.testing.assert_allclose(left.stress+right.stress,full.stress,atol=1e-10)
    # The derivative is also checked without differentiating production code.
    for axis in range(2):
        delta=np.eye(2)[axis]*1e-5
        finite=(constant_body_fields(points+delta,[[0,0],[2,0],[2,3],[0,3]],mat,force).displacement-constant_body_fields(points-delta,[[0,0],[2,0],[2,3],[0,3]],mat,force).displacement)/(2e-5)
        np.testing.assert_allclose(finite,full.gradient[:,:,axis],atol=1e-10)


def test_known_body_boundary_matches_separate_primitive_and_input_guards():
    mat=Material(E=10000,nu=.3,dimension=2,gamma=10)
    v=[[0,0],[2,0],[2,3],[0,3]];spec,_=polygon_region('box',v,[(['u','u'],[0,0])]*4,dict(E=10000,nu=.3),2)
    mesh=Mesh(spec['vertices'],spec['elements'],2,2)
    result=constant_body_fields(mesh.x,v,mat,mat.body_force)
    expected,_=gravity_boundary(mesh,mat)
    np.testing.assert_allclose(result.displacement,expected,atol=1e-13)
    with pytest.raises(ValueError,match='CCW'):constant_body_fields([[0,0]],v[::-1],mat,[0,-10])
