import copy
import numpy as np
import pytest
from test_layered_contact import column
from elasticbem.slip_surface_dd.contact import ClosedInterface,Coulomb
from elasticbem.slip_surface_dd.srm import force_balance
from elasticbem.body_patches import resultant


def patched(*,variable=False):
    model=column((30,0,-10),gamma=10)
    for k,r in enumerate(model['regions']):
        r['material']=dict(E=10000,nu=.3,gamma=0)
        r['body_patches']=[dict(polygon=[[0,k],[2,k],[2,k+.5],[0,k+.5]],gamma_total=20,pressure=[30,0,-10]),
                           dict(polygon=[[0,k+.5],[2,k+.5],[2,k+1],[0,k+1]],gamma_total=10 if variable else 20,pressure=[30,0,-10])]
    return model


def test_partitioned_gravity_matches_unsplit_hydrostatic_column():
    reference=ClosedInterface(column((30,0,-10),gamma=10),backend='dense')
    split=ClosedInterface(patched(),backend='gravity_fmm')
    a=reference.solve(Coulomb(100,.5),pore_pressure=20)
    b=split.solve(Coulomb(100,.5),pore_pressure=20)
    np.testing.assert_allclose(b.compression,a.compression,atol=1e-7,rtol=0)
    for u,v in zip(a.displacement,b.displacement):np.testing.assert_allclose(u,v,atol=1e-9,rtol=0)
    assert max(r['relative_error'] for r in force_balance(split,b))<1e-10
    assert all(len(r['body_patches'])==2 for r in split.regions)


def test_piecewise_total_weight_in_same_mechanical_region():
    problem=ClosedInterface(patched(variable=True),backend='gravity_fmm')
    pressure=np.array([30-10*problem.regions[a]['mesh'].x[i,1] for a,i,_,_ in problem.pairs])
    result=problem.solve(Coulomb(100,.5),pore_pressure=pressure)
    assert result.report['converged']
    assert np.mean(result.compression)==pytest.approx(35,abs=.03)
    assert max(r['relative_error'] for r in force_balance(problem,result))<1e-10
    for r in problem.regions:np.testing.assert_allclose(resultant(r)[:2],[0,-10],atol=1e-10)


@pytest.mark.parametrize('bad',['jump','gap','overlap','negative'])
def test_invalid_partition_rejected(bad):
    model=patched();patches=model['regions'][0]['body_patches']
    if bad=='jump':patches[1]['pressure'][0]+=1
    if bad=='gap':patches.pop()
    if bad=='overlap':patches.append(copy.deepcopy(patches[0]))
    if bad=='negative':patches[0]['pressure']=[-1,0,0]
    with pytest.raises(ValueError):ClosedInterface(model,backend='gravity_fmm')


def test_unsupported_bulk_and_interior_paths_refuse_to_ignore_patches():
    from elasticbem.model import build
    from elasticbem.precision import fields
    from elasticbem.slip_surface_dd.stress import interior_stress
    with pytest.raises(ValueError,match='boundary'):build(patched())
    problem=ClosedInterface(patched(),backend='dense')
    result=problem.solve(Coulomb(100,.5),pore_pressure=20)
    r=problem.regions[0]
    for function in (fields,interior_stress):
        with pytest.raises(ValueError,match='boundary results only'):
            function([[1,.25]],r['mesh'],r['mat'],result.displacement[0],result.traction[0])


def test_explicit_body_sources_match_uniform_region_including_internal_trace():
    from dataclasses import replace
    from elasticbem.body_patches import interior_sources
    from elasticbem.precision import fields, QuadraturePolicy
    r=ClosedInterface(patched(),backend='dense').regions[0]
    mesh=copy.copy(r['mesh']);mesh.requires_body_patch_sources=False
    mat=replace(r['mat'],gamma=10,gravity_direction=(0.,-1.))
    points=np.array([[.5,.2],[1.,.5],[1.5,.8]])
    policy=QuadraturePolicy(stress_tol=1e-6,displacement_tol=1e-10,max_points=2_000_000)
    ru,rs,reports=fields(points,mesh,mat,np.zeros_like(mesh.x),np.zeros_like(mesh.x),policy)
    u,sigma,report=interior_sources(r,points,policy)
    assert all(p['converged'] for p in reports) and report['converged']
    np.testing.assert_allclose(u,ru,atol=1e-10,rtol=0)
    np.testing.assert_allclose(sigma,rs,atol=1e-6,rtol=0)


def test_body_patch_outside_target_matches_independent_volume_quadrature():
    from elasticbem.body_patches import _patch_sources
    from elasticbem.material import kernels,gradients
    from elasticbem.precision import QuadraturePolicy
    patch=ClosedInterface(patched(),backend='dense').regions[0]['body_patches'][0]
    mat=patch['mat'];x=np.array([1.,.8])
    nodes,weights=np.polynomial.legendre.leggauss(48)
    xx,yy=np.meshgrid(nodes+1,(nodes+1)/4,indexing='ij')
    y=np.c_[xx.ravel(),yy.ravel()];w=np.outer(weights,weights).ravel()/4
    U,_=kernels(x[None],y,mat,traction=False)
    dU,_=gradients(x,y,np.zeros_like(y),mat,traction=False)
    expected_u=w@np.einsum('qij,j->qi',U[0],mat.body_force)
    gradient=np.einsum('q,qijl,j->il',w,dU,mat.body_force)
    expected_s=mat.stress((gradient+gradient.T)/2)
    u,sigma,reports=_patch_sources(patch,x[None],QuadraturePolicy(stress_tol=1e-7,displacement_tol=1e-11))
    assert reports[0]['converged']
    np.testing.assert_allclose(u[0],expected_u,atol=1e-11,rtol=0)
    np.testing.assert_allclose(sigma[0],expected_s,atol=1e-7,rtol=0)


def test_explicit_body_source_budget_and_host_guards():
    from elasticbem.body_patches import interior_sources
    from elasticbem.precision import QuadraturePolicy
    r=ClosedInterface(patched(),backend='dense').regions[0]
    with pytest.raises(RuntimeError,match='budget'):
        interior_sources(r,[[.1,.25]],QuadraturePolicy(max_points=1))
    with pytest.raises(ValueError,match='outside'):
        interior_sources(r,[[10,10]])


def test_complete_prescribed_body_field_matches_column_effective_stress():
    from elasticbem.body_patches import interior_fields
    problem=ClosedInterface(patched(),backend='dense')
    result=problem.solve(Coulomb(100,.5),pore_pressure=20)
    points=np.array([[1.,.25],[1.,.75]])
    u,sigma,reports=interior_fields(problem.regions[0],points,result.displacement[0],result.traction[0])
    assert all(r['converged'] and r['stress_convention']=='effective' for r in reports)
    expected_y=-(5+10*(3-points[:,1]))
    np.testing.assert_allclose(sigma[:,1,1],expected_y,atol=.05,rtol=0)
    np.testing.assert_allclose(sigma[:,0,0],.3/.7*expected_y,atol=.05,rtol=0)
    np.testing.assert_allclose(sigma[:,0,1],0,atol=.05,rtol=0)
    stiffness=10000*.7/(1.3*.4)
    np.testing.assert_allclose(u[:,1],-(35*points[:,1]-5*points[:,1]**2)/stiffness,atol=2e-6,rtol=0)
    zero=np.zeros_like(problem.regions[0]['mesh'].x)
    zu,zs,zr=interior_fields(problem.regions[0],points,zero,zero,factor=0)
    np.testing.assert_allclose(zu,0,atol=1e-15)
    np.testing.assert_allclose(zs,0,atol=1e-12)
    assert all(r['converged'] for r in zr)
    with pytest.raises(ValueError,match='strictly inside'):
        interior_fields(problem.regions[0],[[0,.5]],zero,zero)
    for factor in [True,-1,float('nan'),'1']:
        with pytest.raises(ValueError,match='load factor'):
            interior_fields(problem.regions[0],points,zero,zero,factor=factor)
