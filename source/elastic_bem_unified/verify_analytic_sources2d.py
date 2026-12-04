"""P6 exact constant sources vs P2, independent volume U and displacement FD."""
import json,time,traceback
from pathlib import Path
from unittest.mock import patch
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Material,Mesh
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.plastic_integrals import source_fields,source_displacement
from elasticbem.analytic_sources2d import constant_source_fields,constant_source_displacement,gravity_boundary
from elasticbem.gravity import boundary_rhs
from generate_examples import region
from verify_gravity import volume_oracle
from verify_gravity import column_model
from elasticbem.adaptive_problem import AdaptiveProblem
from elasticbem.adaptive_boundary import align_boundary
from verify_plastic_integrals import volume_reference

ROOT=Path(__file__).resolve().parent;OUT=ROOT.parents[1]/'validation/elastoplastic/P6/analytic_sources2d'


def case(vertices,state,shift=0.):
    cell=SupportCell(np.asarray(vertices,float)+shift);mat=Material(dimension=2,state=state,log_reference=.37)
    P=PolynomialStress(cell.center,{(0,0):np.array([[12.,3.,0],[3.,-7.,0],[0,0,4.]])})
    width=np.ptp(cell.vertices,axis=0);face=cell.mesh.curves[0].mean(axis=0);normal=cell.mesh.geometry(0,np.array([[0.]]))[2][0]
    points=np.array([cell.center+.07*width,cell.vertices.max(axis=0)+.4*cell.scale,face-.003*cell.scale*normal])
    actual=constant_source_fields(points,cell,P,mat);expected=source_fields(points,cell,P,mat)
    errors=dict(u=float(np.linalg.norm(actual.displacement-expected.displacement)/np.linalg.norm(expected.displacement)),
                stress=float(np.linalg.norm(actual.stress-expected.stress)/max(np.linalg.norm(expected.stress),1.)))
    face_points=np.vstack([cell.vertices,face]);face_value,face_error=constant_source_displacement(face_points,cell,P,mat);face_reference,_=source_displacement(face_points,cell,P,mat)
    errors['face_displacement']=float(np.linalg.norm(face_value-face_reference)/max(np.linalg.norm(face_reference),1e-15));assert errors['face_displacement']<1e-8,errors
    assert errors['u']<1e-8 and errors['stress']<1e-6,errors
    if shift==0:
        if width.min()/width.max()<.01:
            # A single extremely flat Duffy pyramid underresolves the angular
            # integrand. Refine the independent volume partition as well.
            volumes=[]
            for n in [81,243]:
                pieces=[SupportCell([[0,i/n],[width[0],i/n],[width[0],(i+1)/n],[0,(i+1)/n]]) for i in range(n)]
                volumes.append(np.array([sum((volume_reference(x,piece,P,mat,32) for piece in pieces),np.zeros(2)) for x in points[:2]]))
            errors['volume_reference_refinement']=float(np.linalg.norm(volumes[0]-volumes[1])/np.linalg.norm(volumes[1]))
            assert errors['volume_reference_refinement']<1e-8,errors
            volume=volumes[-1]
        else:volume=np.array([volume_reference(x,cell,P,mat,128) for x in points[:2]])
        errors['independent_volume_u']=float(np.linalg.norm(actual.displacement[:2]-volume)/np.linalg.norm(volume))
        assert errors['independent_volume_u']<1e-8,errors
        h=1e-4*width.min();gradient=[]
        for axis in range(2):
            delta=np.eye(2)[axis]*h
            gradient.append((constant_source_fields(points+delta,cell,P,mat).displacement-constant_source_fields(points-delta,cell,P,mat).displacement)/(2*h))
        fd=np.stack(gradient,axis=-1);errors['displacement_fd_gradient']=float(np.linalg.norm(actual.gradient-fd)/max(np.linalg.norm(actual.gradient),1e-15))
        assert errors['displacement_fd_gradient']<1e-5,errors
    try:constant_source_fields([face],cell,P,mat)
    except ValueError:pass
    else:raise AssertionError('Ambiguous source face stress accepted.')
    return errors


def gravity_case(state,n,shift=0.):
    spec,_=region('box',2,n);vertices=np.asarray(spec['vertices'])+shift;mesh=Mesh(vertices,spec['elements'],2,2)
    mat=Material(dimension=2,state=state,gamma=20.,gravity_direction=(-2.,1.))
    value,report=gravity_boundary(mesh,mat);reference,_=boundary_rhs(mesh,mat)
    relative=float(np.linalg.norm(value-reference)/np.linalg.norm(reference));assert relative<1e-8,relative
    ids=sorted(set([0,len(value)//2,len(value)-1]));volume=np.array([volume_oracle(mesh.x[j]-shift,mat,96,512) for j in ids])
    volume_error=float(np.linalg.norm(value[ids]-volume)/np.linalg.norm(volume));assert volume_error<1e-8,volume_error
    zero,_=gravity_boundary(mesh,Material(dimension=2,state=state,gamma=0.));np.testing.assert_array_equal(zero,0.)
    return dict(relative_to_P1=relative,relative_to_independent_volume=volume_error,shift=shift,report=report)


def coupled_gravity():
    model=column_model(2,'plane_strain');spec=model['regions'][0];spec['material'].update(model='mohr_coulomb',c=2.,phi_deg=0.,psi_deg=0.)
    spec['plastic_support']=[dict(vertices=[[i/3,0],[(i+1)/3,0],[(i+1)/3,1],[i/3,1]],id=f'gravity:{i}',level=0) for i in range(3)]
    model=align_boundary(model)[0];model['nonlinear']=dict(method='reduced_lu')
    exact=AdaptiveProblem(model)
    with patch('elasticbem.adaptive_problem.gravity_boundary',side_effect=boundary_rhs):numerical=AdaptiveProblem(model)
    a=exact.initial_state();b=numerical.initial_state();maximum=0.
    for factor in [.5,.2,.5]:
        a=exact.commit(a,exact.trial(factor,a));b=numerical.commit(b,numerical.trial(factor,b))
        maximum=max(maximum,float(np.linalg.norm(a.boundary_unknown-b.boundary_unknown)/max(np.linalg.norm(b.boundary_unknown),1e-12)))
        for left,right in zip(a.plastic_states,b.plastic_states):
            maximum=max(maximum,float(np.linalg.norm(left.stress-right.stress)/max(np.linalg.norm(right.stress),1.)),float(np.linalg.norm(left.plastic_strain-right.plastic_strain)/max(np.linalg.norm(right.plastic_strain),1e-12)))
    assert maximum<1e-6,maximum
    return dict(factors=[.5,.2,.5],maximum_boundary_stress_history_relative_difference=maximum)


def run():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    with threadpool_limits(1):
        start=time.perf_counter()
        try:row=dict(test='coupled plastic loading/unloading exact vs P1 numerical gravity',status='PASS',detail=coupled_gravity())
        except Exception:row=dict(test='coupled plastic loading/unloading exact vs P1 numerical gravity',status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
        for state in ['plane_strain','plane_stress']:
            for name,vertices,shift in [('triangle',[[0,0],[1,0],[0,1]],0),('quad',[[0,0],[1,.2],[1.1,1],[.1,.8]],0),('thin strip',[[0,0],[1/243,0],[1/243,1],[0,1]],0),('translated box',[[0,0],[1,0],[1,1],[0,1]],1e6)]:
                start=time.perf_counter()
                try:row=dict(test=f'{state} {name}',status='PASS',detail=case(vertices,state,shift))
                except Exception:row=dict(test=f'{state} {name}',status='FAIL',traceback=traceback.format_exc())
                row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
            for n,shift in [(1,0.),(2,0.),(3,0.),(2,1e6)]:
                start=time.perf_counter()
                try:row=dict(test=f'{state} analytic gravity n{n} shift{shift}',status='PASS',detail=gravity_case(state,n,shift))
                except Exception:row=dict(test=f'{state} analytic gravity n{n} shift{shift}',status='FAIL',traceback=traceback.format_exc())
                row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    report=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases)
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');return int(report['status']!='PASS')


if __name__=='__main__':raise SystemExit(run())
