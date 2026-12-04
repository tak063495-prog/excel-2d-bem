"""P6 boundary subdivision: prescribed polynomials and bonded geometry survive."""
import copy,json
from pathlib import Path
import numpy as np
from elasticbem import Mesh
from elasticbem.adaptive_boundary import align_boundary
from elasticbem.adaptive_problem import boundary_key
from elasticbem.gravity import measure
from generate_examples import region,two_material_model


def mesh(spec,model):return Mesh(spec['vertices'],spec['elements'],2,spec.get('element_order',model.get('element_order',2)))


def run():
    cases=[]
    for order in [0,2]:
        spec,_=region('box',2,1,order=order);old=mesh(spec,{})
        polynomial=lambda x:np.c_[1+2*x[:,0]+3*x[:,1]**2,4-x[:,0]**2+2*x[:,1]]
        spec['boundary_conditions']=[dict(elements=[e],type=['u','t'],values=polynomial(old.x[e*old.nfield:(e+1)*old.nfield]).tolist()) for e in range(old.ne)]
        spec['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,.37],[0,.37]]),dict(vertices=[[0,.37],[1,.37],[1,1],[0,1]])]
        model=dict(dimension=2,element_order=order,regions=[spec]);before=copy.deepcopy(model)
        refined,changed=align_boundary(model);new=mesh(refined['regions'][0],refined)
        assert changed and new.ne==6 and model==before
        assert abs(measure(new)-measure(old))<1e-12
        for bc in refined['regions'][0]['boundary_conditions']:
            e=bc['elements'][0];points=new.x[e*new.nfield:(e+1)*new.nfield]
            parent=next(j for j in range(old.ne) if all(old.closest(j,p)[1]<1e-10 for p in points))
            params=np.array([old.closest(parent,p)[0] for p in points])
            expected=old.shape(params)@np.asarray(spec['boundary_conditions'][parent]['values'])
            np.testing.assert_allclose(bc['values'],expected,atol=1e-13,rtol=1e-13)
        repeated,changed_again=align_boundary(refined)
        assert not changed_again and repeated==refined and boundary_key(repeated)==boundary_key(refined)
        cases.append(dict(test=f'order {order} prescribed interpolation, area, immutable input and idempotent cache',status='PASS'))
    model=two_material_model(2,n=1)
    model['regions'][0]['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,.37],[0,.37]]),dict(vertices=[[0,.37],[1,.37],[1,1],[0,1]])]
    refined,changed=align_boundary(model);a,b=[mesh(r,refined) for r in refined['regions']];interface=refined['interfaces'][0]
    assert changed and len(interface['elements_a'])==2 and len(interface['elements_b'])==2
    for e,f in zip(interface['elements_a'],interface['elements_b']):np.testing.assert_allclose(a.curves[e],b.curves[f][::-1],atol=1e-13)
    cases.append(dict(test='support cuts propagate through elastic bonded neighbour',status='PASS'))
    curved=copy.deepcopy(model);spec=curved['regions'][1]
    old_mesh=mesh(spec,curved)
    edge=next(e for e,c in enumerate(old_mesh.curves) if np.all(c[:,1]==0))
    spec['vertices'][spec['elements'][edge][1]][1]=-.05
    old_mesh=mesh(spec,curved);refined,_=align_boundary(curved);new_mesh=mesh(refined['regions'][1],refined)
    # This curved elastic edge is unrelated to the support cuts, but another
    # edge in the same region is subdivided by the bonded-interface cut.
    assert any(np.max(abs(c-old_mesh.curves[edge]))<1e-13 for c in new_mesh.curves)
    assert abs(measure(new_mesh)-measure(old_mesh))<1e-12
    cases.append(dict(test='curved elastic neighbour geometry preserved during another edge cut',status='PASS'))
    duplicate=copy.deepcopy(model);duplicate['regions'][0]['boundary_conditions']*=2
    try:align_boundary(duplicate)
    except ValueError:pass
    else:raise AssertionError('Duplicate BCs silently normalized.')
    cases.append(dict(test='duplicate boundary conditions rejected',status='PASS'))
    out=Path(__file__).resolve().parents[2]/'validation/elastoplastic/P6/boundary';out.mkdir(parents=True,exist_ok=True)
    report=dict(status='PASS',cases=cases);(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report),flush=True)


if __name__=='__main__':run()
