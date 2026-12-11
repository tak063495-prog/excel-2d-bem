"""Independent column checks for selected contact and prescribed effective stress."""
import copy
import numpy as np
import pytest

from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.srm import force_balance


def column(pressure=(0,0,0), gamma=20):
    regions=[];sides=[]
    for k in range(3):
        conditions=[None if k else (['u','u'],[0,0]), (['u','t'],[0,0]),
                    None if k<2 else (['t','t'],[0,-5]), (['u','t'],[0,0])]
        r,s=polygon_region(f'r{k}',[(0,k),(2,k),(2,k+1),(0,k+1)],conditions,
                           dict(E=10000,nu=.3,gamma=gamma,pore_pressure_affine=list(pressure)),.5)
        regions.append(r);sides.append(s)
    return dict(dimension=2,state='plane_strain',regions=regions,equilibrium_compatibility=True,
                interfaces=[dict(region_a=f'r{k}',region_b=f'r{k+1}',elements_a=sides[k][2],
                                 elements_b=sides[k+1][0][::-1],contact=k==0) for k in range(2)])


def test_selected_contact_keeps_other_layer_bonded():
    problem=ClosedInterface(column(),backend='dense')
    assert 2*problem.count==len(problem.boundary.pairs)
    law=Coulomb(np.linspace(50,100,problem.count),np.full(problem.count,.5))
    result=problem.solve(law)
    assert result.report['converged']
    assert max(r['relative_error'] for r in force_balance(problem,result))<1e-10
    assert np.mean(result.compression)==pytest.approx(45,abs=.02)
    selected=set(problem.pairs)
    for a,i,b,j in problem.boundary.pairs:
        if (a,i,b,j) not in selected:
            np.testing.assert_allclose(result.displacement[a][i],result.displacement[b][j],atol=1e-12)


def test_constant_pressure_not_subtracted_twice():
    dry=ClosedInterface(column(),backend='dense')
    wet=ClosedInterface(column((30,0,0)),backend='dense')
    a=dry.solve(Coulomb(100,.5))
    b=wet.solve(Coulomb(100,.5),pore_pressure=30)
    np.testing.assert_allclose(b.compression-a.compression,30,atol=1e-8)
    np.testing.assert_allclose(b.capacity,a.capacity,atol=1e-8)
    for u,v in zip(a.displacement,b.displacement):np.testing.assert_allclose(u,v,atol=1e-10)


def test_hydrostatic_column_uses_saturated_total_weight_and_gradient():
    problem=ClosedInterface(column((30,0,-10),gamma=10),backend='gravity_fmm')
    pressure=np.array([30-10*problem.regions[a]['mesh'].x[i,1] for a,i,_,_ in problem.pairs])
    result=problem.solve(Coulomb(100,.5),pore_pressure=pressure)
    # gamma_sat=20, gamma_w=10, surface surcharge=5, depth=2.
    assert result.report['converged']
    assert np.mean(result.compression)==pytest.approx(45,abs=.02)
    assert np.mean(result.compression-pressure)==pytest.approx(25,abs=.02)
    assert max(r['relative_error'] for r in force_balance(problem,result))<1e-10


@pytest.mark.parametrize('c,f',[([-1,1],.5),([1,float('nan')],.5),(1,[-.1,.1]),([[1,2]],.5)])
def test_invalid_nodal_strength_rejected(c,f):
    with pytest.raises(ValueError):Coulomb(c,f)


def test_pressure_sign_is_checked_at_corners_between_field_nodes():
    # p=x+3-y-.01 is negative only near the top-left vertex. All discontinuous
    # field nodes on this mesh miss that negative corner.
    with pytest.raises(ValueError,match='phreatic'):
        ClosedInterface(column((2.99,1,-1)),backend='dense')
