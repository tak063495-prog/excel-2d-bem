"""Check radial/corner partition geometry and independent batched quadrature."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import warnings

import numpy as np
from threadpoolctl import threadpool_limits

from refine_corner import ROOT, corner_partition, corner_fan
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.benchmarks import cylinder_model, polygon_boundary, slope_case
from elasticbem.material import Material
from elasticbem.meshes import Mesh
from elasticbem.plastic_support import SupportCell
from elasticbem.plastic_matrices import constant_source_matrices,_far_matrix_rules,_numerical_matrices
from elasticbem.constitutive_mc import tensor
from elasticbem.linear_source_matrices import linear_source_columns
from elasticbem.polynomial_state import PolynomialPatch
from elasticbem.plastic_integrals import source_displacement,source_fields
from elasticbem.precision import fields, QuadraturePolicy,_straight_query


def geometry():
    default=cylinder_model(8,4)
    graded=cylinder_model(8,4,radial_grading=1.65)
    assert default==cylinder_model(8,4,radial_grading=1.)
    a,b=[m['regions'][0] for m in (default,graded)]
    assert all(a[k]==b[k] for k in a if k!='plastic_support')
    cells=[SupportCell(s['vertices']) for s in b['plastic_support']]
    radii=np.array([c.vertices[0,0] for c in cells[::8]]+[2.])
    assert np.all(np.diff(np.diff(radii))>0)
    assert abs(sum(c.measure for c in cells)-8*1.5*np.sin(np.pi/16))<1e-13
    band=cylinder_model(8,6,inner_band_rings=4)['regions'][0]
    band_cells=[SupportCell(s['vertices']) for s in band['plastic_support']]
    np.testing.assert_allclose([c.vertices[0,0] for c in band_cells[::8]],[1,1.0625,1.125,1.1875,1.25,1.625])
    assert abs(sum(c.measure for c in band_cells)-sum(c.measure for c in cells))<1e-13
    for count in (True,0,6,1.5):
        try:cylinder_model(8,6,inner_band_rings=count)
        except ValueError:pass
        else:raise AssertionError('Invalid band count accepted.')
    for grad in (True,0.,.9,np.nan,np.inf,1000.):
        try: cylinder_model(4,2,radial_grading=grad)
        except ValueError: pass
        else: raise AssertionError('Invalid grading accepted.')
    manifest=json.loads((ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    base=slope_case(manifest,'Case1')['regions'][0]['plastic_support']
    before=json.dumps(base)
    counts=[]
    for level in (0,1,3,5):
        specs=corner_partition(base,level)
        assert len({s['id'] for s in specs})==len(specs)
        validate_polygon_partition(manifest['vertices'],[SupportCell(s['vertices']) for s in specs])
        counts.append(len(specs))
    assert json.dumps(base)==before and np.all(np.diff(counts)>0)
    fan=corner_fan(base,5)
    assert len({s['id'] for s in fan})==len(fan) and json.dumps(base)==before
    partition=validate_polygon_partition(manifest['vertices'],[SupportCell(s['vertices']) for s in fan])
    return dict(radii=radii.tolist(),corner_counts=counts,fan=partition)


def integration():
    bc=dict(type=['t','t'],values=[0.,0.])
    v,e,_=polygon_boundary([[0.,0.],[2.,0.],[2.,1.],[0.,1.]],[bc]*4,.3)
    mesh=Mesh(v,e,2,2)
    rng=np.random.default_rng(3109)
    u=rng.normal(0.,.0001,mesh.x.shape)
    t=rng.normal(0.,2.,mesh.x.shape)
    rows=[]
    for mode,budget,gamma,stress_state in [('auto',200000,20.,'plane_strain'),('gauss',40,0.,'plane_stress'),('auto',39,20.,'plane_stress'),('de',200000,0.,'plane_strain')]:
        mat=Material(dimension=2,gamma=gamma,state=stress_state)
        pol=QuadraturePolicy(mode=mode,max_points=budget,displacement_tol=1e-10,stress_tol=1e-6)
        query=[[.13,.031],[1.45,.48],[.91,-.4]]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            au,ast,ar=fields(query,mesh,mat,u,t,pol)
            bu,bst,br=fields(query,mesh,mat,u,t,replace(pol,batch_far_2d=True))
        np.testing.assert_allclose(au,bu,atol=1e-15,rtol=1e-12)
        np.testing.assert_allclose(ast,bst,atol=1e-11,rtol=1e-12)
        for left,right in zip(ar,br):
            for key in ('error_code','converged','value_available'):
                assert left[key]==right[key]
            for l,r in zip(left.get('element_reports',[]),right.get('element_reports',[])):
                for k in ('element','evaluations','method','reason','converged'):
                    assert l[k]==r[k],(k,l[k],r[k])
                if l['error_estimate'] is None:
                    assert r['error_estimate'] is None
                else:
                    np.testing.assert_allclose(l['error_estimate'],r['error_estimate'],atol=1e-13)
        rows.append(dict(mode=mode,budget=budget,status=[r['error_code'] for r in br],
                         maximum_stress_difference=float(np.nanmax(abs(ast-bst)))))
    return rows


def source_fallback():
    cell=SupportCell([[0,0],[1,0],[1,1],[0,1]])
    points=[[.5,.5],[2.,2.],[7.,7.],[50.,50.]]
    mat=Material(dimension=2)
    args=(points,cell,mat,[0,1,2,3])
    u,e,checks=constant_source_matrices(*args,gradient=True,partition_fallback=True)
    ref_u,ref_e,full_checks=constant_source_matrices(*args,gradient=True)
    methods=[c.get('method','numerical') for c in checks]
    assert 'batched regular 2D matrix' in methods and 'analytic constant 2D matrix' in methods
    assert all(c['converged'] for c in checks+full_checks)
    for i,q in enumerate(points):
        su,se,sr=constant_source_matrices([q],*args[1:],gradient=True)
        assert (sr[0].get('method')=='analytic constant 2D matrix')==(methods[i]=='analytic constant 2D matrix')
        np.testing.assert_allclose(u[i],su[0],atol=1e-13)
        np.testing.assert_allclose(e[i],se[0],atol=1e-13)
    ds=mat.stress(np.moveaxis(e-ref_e,-1,1))
    stress_difference=float(np.linalg.norm(ds,axis=(2,3)).max())
    assert stress_difference<1e-8
    np.testing.assert_allclose(u,ref_u,rtol=1e-10,atol=1e-13)
    probes=np.array([[.481,-.201],[.93,-.21],[50.,50.]])
    basis=np.array([tensor(np.eye(6)[i])*mat.E for i in (0,1,2,3)])
    controls=(cell,mat,basis,True,1e-10,1e-13,1e-8)
    complete,seeds=_far_matrix_rules(probes,*controls)
    assert list(complete)==[2] and list(seeds)==[0,1]
    a,b,continued=_numerical_matrices(probes[:2],*controls,5000000,seeds)
    c,d,scalar=_numerical_matrices(probes[:2],*controls,5000000)
    np.testing.assert_allclose(a,c,atol=1e-13);np.testing.assert_allclose(b,d,atol=1e-13)
    counts=[r['evaluations'] for r in continued]
    assert counts==[r['evaluations'] for r in scalar]
    try:_numerical_matrices(probes[:1],*controls,counts[0]-1,{0:seeds[0]})
    except RuntimeError as exc:assert 'budget' in str(exc)
    else:raise AssertionError('An unresolved batch reset the point budget.')
    return dict(methods=methods,stress_difference_kPa=stress_difference,resumed_evaluations=counts)


def straight_geometry():
    line=np.array([[0.,0.],[3.,0.],[3.,1.],[1.,1.],[1.,3.],[0.,3.]])
    report=[]
    for order in (0,2):
        mid=(line+np.roll(line,-1,axis=0))/2
        vertices=np.vstack([line,mid]) if order==2 else line
        elements=[[i,len(line)+i,(i+1)%len(line)] if order==2 else [i,(i+1)%len(line)] for i in range(len(line))]
        mesh=Mesh(vertices,elements,2,order)
        assert _straight_query(mesh,np.array([.31,2.8]),QuadraturePolicy()) is None
        for xy in [[.31,2.81],[1.03,1.21],[-.1,.4],[1.4,.99991]]:
            point=np.array(xy)
            trial=_straight_query(mesh,point,QuadraturePolicy())
            assert trial is not None
            geoms,inside=trial
            assert inside==mesh.inside(point)
            for i,(s,d) in enumerate(geoms):
                rs,rd=mesh.closest(i,point)
                np.testing.assert_allclose(s,rs,atol=2e-14);assert abs(d-rd)<2e-14
            report.append(dict(order=order,point=xy,inside=inside))
    return report


def linear_columns():
    cell=SupportCell([[13.,2.],[14.1,2.2],[13.4,3.]])
    patch=PolynomialPatch(cell,1)
    rng=np.random.default_rng(7253)
    basis=[patch.polynomial(np.stack([tensor(np.r_[v,0.,0.]) for v in rng.normal(size=(3,4))])) for _ in range(3)]
    reports=[]
    for state in ('plane_strain','plane_stress'):
        mat=Material(E=30000.,nu=.3,dimension=2,state=state)
        for gradient in (False,True):
            points=np.vstack(([15.,4.],patch.points[0],[13.57,2.103],cell.vertices[0] if not gradient else patch.points.mean(axis=0)))
            u,eps,checks=linear_source_columns(points,cell,basis,mat,gradient)
            assert {r['method'] for r in checks}=={'linear source regular rules','linear source scalar fallback'}
            for r in checks:
                if 'per_column_evaluations' in r:
                    shared=r['shared_evaluations']
                    assert r['evaluations']==shared+sum(n-shared for n in r['per_column_evaluations'])
            du=ds=0.
            for j,p in enumerate(basis):
                if gradient:
                    independent=source_fields(points,cell,p,mat)
                    displ=independent.displacement
                    ds=max(ds,float(np.linalg.norm(mat.stress(independent.strain-eps[:,:,:,j]),axis=(1,2)).max()))
                else:displ=source_displacement(points,cell,p,mat,max_level=8)[0]
                du=max(du,float(np.linalg.norm(displ-u[:,:,j],axis=1).max()))
            assert du<1e-13 and ds<1e-8
            reports.append(dict(state=state,gradient=gradient,displacement_difference_m=du,stress_difference_kPa=ds))
    return reports


def mixed_assembly():
    from copy import deepcopy
    from elasticbem.polynomial_state import triangular_state_model
    from elasticbem.parallel_benchmark import benchmark_problem
    from verify_elastoplastic import affine_model
    rows=[]
    for state in ('plane_stress','plane_strain'):
        model,_=affine_model(2,state)
        model=triangular_state_model(model,1)
        model['regions'][0]['plastic_support'][0]['degree']=0
        model['nonlinear']=dict(method='reduced_lu',point_workers=1,max_unknowns=2000)
        fast=deepcopy(model);fast['nonlinear']['partition_source_fallback']=True
        reference,batched=benchmark_problem(model),benchmark_problem(fast)
        differences={}
        for k in ('Q','R','S'):
            original,current=getattr(reference,k),getattr(batched,k)
            np.testing.assert_allclose(original,current,rtol=1e-9,atol=1e-11)
            differences[k]=float(np.max(np.abs(original-current)))
        states=[]
        for solver in (reference,batched):
            virgin=solver.initial_state();trial=solver.trial(.5,virgin)
            states.append(solver.commit(virgin,trial))
            assert trial.report['converged'] and trial.report['parent_preserved']
        difference=max(np.linalg.norm(a.stress-b.stress) for a,b in zip(states[0].plastic_states,states[1].plastic_states))
        assert difference<1e-8
        rows.append(dict(state=state,maximum_coefficient_differences=differences,maximum_stress_difference_kPa=difference))
    return rows


def active_newton():
    from copy import deepcopy
    from elasticbem.elastic_elimination import active_directions
    from elasticbem.parallel_benchmark import benchmark_problem
    from verify_elastoplastic import affine_model
    rng=np.random.default_rng(921)
    J=np.eye(16)
    J[[0,4,11]]+=rng.normal(0,.1,(3,16))
    residual=rng.normal(size=16)
    kind,step=next(active_directions(J,residual))
    assert kind=='active_newton'
    np.testing.assert_allclose(step,np.linalg.solve(J,-residual),rtol=1e-13,atol=1e-14)
    singular=np.array([[1.,1.],[2.,2.]])
    kind,step=next(active_directions(singular,np.ones(2)))
    assert kind=='active_damped' and np.linalg.norm(singular@step+1)<np.sqrt(2)
    model,_=affine_model(2,'plane_strain')
    model['nonlinear']=dict(method='reduced_lu',max_unknowns=2000)
    changed=deepcopy(model);changed['nonlinear']['active_globalization']=True
    a,b=benchmark_problem(model),benchmark_problem(changed)
    virgin=a.initial_state();other=b.initial_state();p=rng.normal(0,1e-4,a.np)
    entry=lambda problem,parent:problem.reduced_residual(p,.5,parent,1e-13,True)[-1]
    np.testing.assert_allclose(entry(a,virgin),entry(b,other),rtol=1e-13,atol=1e-14)
    s=a.commit(virgin,a.trial(.5,virgin));trial=b.trial(.5,other);t=b.commit(other,trial)
    assert trial.report['converged'] and trial.report['parent_preserved'] and trial.report['accepted_directions']
    maximum=max(np.linalg.norm(x.stress-y.stress) for x,y in zip(s.plastic_states,t.plastic_states))
    assert maximum<1e-8
    return dict(singular_direction=kind,maximum_stress_difference_kPa=maximum,accepted_directions=trial.report['accepted_directions'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    with threadpool_limits(1):
        report=dict(geometry=geometry(),integration=integration(),source_fallback=source_fallback(),straight_geometry=straight_geometry(),linear_columns=linear_columns(),mixed_assembly=mixed_assembly(),active_newton=active_newton(),status='PASS')
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(report))
