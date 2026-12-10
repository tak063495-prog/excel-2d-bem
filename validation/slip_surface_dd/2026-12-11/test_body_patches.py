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
