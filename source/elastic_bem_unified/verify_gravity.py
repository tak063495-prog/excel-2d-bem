"""P1 gravity: independent volume oracle, analytic columns, interfaces, I/O."""
import copy
import contextlib
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
import traceback

import numpy as np
from numpy.polynomial.legendre import leggauss
import psutil
from threadpoolctl import threadpool_limits, threadpool_info
from elasticbem import Material, Mesh, solve_model, fields
from elasticbem.gravity import integrand, measure
from elasticbem.io import save
from generate_examples import region, block_model, two_material_model, box_mesh

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P1'


def volume_oracle(x,mat,face_order=64,radial_order=256):
    """Numerically integrate U b over the unit box, independent of Mesh/U code.

    Signed Duffy pyramids from x to each rectangular box face resolve the
    integrable singularity at interior/face/corner targets. The radial integral
    is numerical, including the 2D log, with no homogeneity/area correction.
    """
    d=mat.dimension; z,w=leggauss(face_order); z=(z+1)/2; w=w/2
    a,v=leggauss(radial_order if d==2 else 4); a=(a+1)/2; v=v/2
    if d==2: yz=z[:,None]; weights=w
    else:
        yz=np.stack(np.meshgrid(z,z,indexing='ij'),axis=-1).reshape(-1,2)
        weights=(w[:,None]*w[None,:]).ravel()
    mu=mat.E/(2*(1+mat.nu))
    nu=mat.nu/(1+mat.nu) if d==2 and mat.state=='plane_stress' else mat.nu
    total=np.zeros(d)
    for axis in range(d):
        other=[j for j in range(d) if j!=axis]
        for side in [0.,1.]:
            signed_height=(side-x[axis])*(2*side-1)
            if signed_height==0: continue
            face=np.empty((len(yz),d)); face[:,axis]=side; face[:,other]=yz
            delta=a[:,None,None]*(face[None]-x)
            distance=np.linalg.norm(delta,axis=-1)
            h=delta/distance[...,None]
            hh=h[..., :,None]*h[...,None,:]
            if d==2:
                U=(-(3-4*nu)*np.eye(d)*np.log(distance[...,None,None]/mat.log_reference)+hh)/(8*np.pi*mu*(1-nu))
            else:
                U=((3-4*nu)*np.eye(d)+hh)/(16*np.pi*mu*(1-nu)*distance[...,None,None])
            jac=signed_height*(v*a**(d-1))[:,None]*weights[None,:]
            total+=np.einsum('rq,rqij,j->i',jac,U,mat.body_force)
    return total


def surface_at(x,mesh,mat):
    uv=np.zeros(mat.dimension); grad=np.zeros((mat.dimension,mat.dimension))
    for e in range(mesh.ne):
        # At exactly flat face/edge/corner targets the corresponding face
        # contributes identically zero, independent of its singular kernel.
        c=mesh.curves[e]
        if mat.dimension==2:
            tangent=c[-1]-c[0]; n=np.array([tangent[1],-tangent[0]])
        else: n=np.cross(c[1]-c[0],c[2]-c[0])
        if np.all((c-x)@n==0): continue
        s,w=mesh.integration_rule(e,x,level=4,order=64 if mat.dimension==2 else 32)
        y,j,n=mesh.geometry(e,s); u,g=integrand(x,y,n,mat,True)
        uv+=(w*j)@u; grad+=np.einsum('q,qij->ij',w*j,g)
    return uv,grad


def column_model(d,state,n=1,order=2,joined=False,shift=None):
    if joined:
        model=two_material_model(d,state,n=n,order=order)
        for r in model['regions']: r['boundary_conditions']=[]
        # Recover box face membership directly from geometry, independently of
        # the prior tension fixture's boundary-condition choices.
    else:
        r,_=region('column',d,n,order=order)
        model=dict(dimension=d,regions=[r])
        if d==2: model['state']=state
    height=2 if joined else 1
    for k,r in enumerate(model['regions']):
        v=np.asarray(r['vertices']); ee=np.asarray(r['elements'])
        r['material']['gamma']=20.+10*k
        r['boundary_conditions']=[]
        for e,ids in enumerate(ee):
            coords=v[ids]; kinds=['t']*d
            if np.all(coords[:,0]==0): kinds=['u']*d
            elif np.all(coords[:,0]==height): pass
            else:
                axis=next((j for j in range(1,d) if np.all(coords[:,j]==0) or np.all(coords[:,j]==1)),None)
                if axis is None: continue  # shared interface
                kinds[axis]='u'
            r['boundary_conditions'].append(dict(elements=[e],type=kinds,values=[0.]*d))
        r['interior_points']=[[k+.5]+[.5]*(d-1)]
        if order==2: r['interior_points'].append([k+.37]+[.5]*(d-2)+[.99999])
    model.update(solver=dict(backend='dense'),gravity_direction=[-1.]+[0.]*(d-1),
                 linear_solver=dict(rtol=1e-11),integration=dict(boundary_order=20,self_order=96))
    if shift is not None:
        for r in model['regions']:
            r['vertices']=(np.asarray(r['vertices'])+shift).tolist()
            r['interior_points']=(np.asarray(r['interior_points'])+shift).tolist()
    return model


def column_case(model,name):
    (OUT/'inputs'/f'{name}.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
    regions,uu,tt,report=solve_model(model)
    assert report['converged'], report
    shift=np.min(regions[0]['mesh'].vertices,axis=0)
    force=np.zeros(model['dimension']); weight=np.zeros_like(force)
    uerror=0.; serror=0.; offset=0.
    gammas=[r['mat'].gamma for r in regions]
    for k,(r,u,t) in enumerate(zip(regions,uu,tt)):
        mesh=r['mesh']; mat=r['mat']; modulus=mat.lam+2*mat.mu
        z=mesh.x[:,0]-shift[0]-k
        above=sum(gammas[k+1:])
        exact=offset+(mat.gamma*(.5*z*z-z)-above*z)/modulus
        uerror=max(uerror,float(np.max(abs(u[:,0]-exact))),float(np.max(abs(u[:,1:]))))
        points=np.asarray(r['spec']['interior_points'])
        uv,sv,checks=fields(points,mesh,mat,u,t)
        assert all(check['converged'] for check in checks), checks
        for point,value,stress in zip(points,uv,sv):
            z=point[0]-shift[0]-k
            eps=np.zeros((mat.dimension,)*2); eps[0,0]=(-mat.gamma*(1-z)-above)/modulus
            serror=max(serror,float(np.max(abs(stress-mat.stress(eps)))))
            uerror=max(uerror,abs(float(value[0])-(offset+(mat.gamma*(.5*z*z-z)-above*z)/modulus)))
        s,w=mesh.regular_rule(24)
        for e in range(mesh.ne): force+=(w*mesh.geometry(e,s)[1])@(mesh.shape(s)@t[mesh.nfield*e:mesh.nfield*(e+1)])
        weight+=mat.body_force*measure(mesh)
        offset+=(-.5*mat.gamma-above)/modulus
    balance=float(np.linalg.norm(force+weight)/np.linalg.norm(weight))
    if model['regions'][0].get('element_order',2)==2:
        assert uerror<1e-8 and serror<1e-3,(uerror,serror)
        assert balance<1e-7,balance
    assert report['interface_displacement_jump_max']==0 and report['interface_traction_imbalance_max']==0
    return dict(displacement_max_error_m=uerror,stress_max_error_kPa=serror,
                resultant_imbalance_kN=(force+weight).tolist(),relative_equilibrium_error=balance,
                residual=report['true_relative_residual'],seconds=report['seconds'])


def main():
    OUT.mkdir(parents=True,exist_ok=True); (OUT/'inputs').mkdir(exist_ok=True)
    cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try: detail=fn(); item=dict(test=name,status='PASS',detail=detail)
        except Exception: item=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        item['seconds']=time.perf_counter()-start;cases.append(item)
        print(json.dumps(item),flush=True)
    def volume_case(d,state):
        v,e,_=box_mesh(d,1); mesh=Mesh(v,e,d,2)
        mat=Material(dimension=d,state=state,gamma=20.,gravity_direction=tuple(range(1,d+1)))
        details=[]
        for x in [np.full(d,.23),np.full(d,2.),np.zeros(d),np.r_[.05,np.full(d-1,.37)]]:
            actual,gradient=surface_at(x,mesh,mat)
            reference=volume_oracle(x,mat)
            finer=volume_oracle(x,mat,face_order=96,radial_order=384)
            oracle_change=np.linalg.norm(reference-finer)/max(np.linalg.norm(finer),1e-12)
            error=np.linalg.norm(actual-finer)/max(np.linalg.norm(finer),1e-12)
            assert oracle_change<1e-8 and error<1e-8,(x,oracle_change,error)
            if np.any(x):
                h=1e-4
                numerical=np.column_stack([(volume_oracle(x+np.eye(d)[j]*h,mat,96,384)-volume_oracle(x-np.eye(d)[j]*h,mat,96,384))/(2*h) for j in range(d)])
                gradient_error=np.linalg.norm(gradient-numerical)/max(np.linalg.norm(numerical),mat.gamma/mat.E)
                assert gradient_error<1e-6,(x,gradient_error)
            else: gradient_error=None
            details.append(dict(point=x.tolist(),relative_displacement_error=float(error),
                                volume_refinement_relative=float(oracle_change),
                                displacement_absolute_error_m=float(np.linalg.norm(actual-finer)),
                                gradient_relative_error=None if gradient_error is None else float(gradient_error)))
        return details
    def zero_case():
        results=[]
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            model=block_model(d,state);model['solver']={'backend':'dense'}
            _,u,t,_=solve_model(model)
            model['regions'][0]['material']['gamma']=0.
            _,v,s,_=solve_model(model)
            for a,b in zip(u+t,v+s): np.testing.assert_array_equal(a,b)
            results.append(state)
        return results
    def invalid_case():
        for kw in [dict(gamma=-1.),dict(gamma=float('nan')),dict(gravity_direction=[0,0]),dict(gravity_direction=[1,0,0]),dict(gravity_direction=[np.inf,0])]:
            try: Material(dimension=2,**kw)
            except ValueError: continue
            raise AssertionError(kw)
        return 'negative/nonfinite weight and invalid direction rejected'
    def default_direction():
        model=column_model(2,'plane_strain'); _,u,t,_=solve_model(model)
        rotation=np.array([[0.,-1.],[1.,0.]])
        model.pop('gravity_direction')
        for r in model['regions']:
            r['vertices']=(np.asarray(r['vertices'])@rotation.T).tolist()
            for bc in r['boundary_conditions']: bc['type']=bc['type'][::-1]
        _,v,s,report=solve_model(model)
        for a,b in zip(u+t,v+s): np.testing.assert_allclose(b,a@rotation.T,atol=1e-10,rtol=1e-8)
        assert report['gravity'][0]['body_force_kN_m3']==[0.,-20.]
        return 'default downward gravity agrees with rotated manufactured column'
    def io_roundtrip():
        model=column_model(2,'plane_strain')
        output=OUT/'io_roundtrip';output.mkdir(exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()): assert save(model,output)==0
        report=json.loads((output/'report.json').read_text())
        np.testing.assert_allclose(report['regions'][0]['resultant_body_force_kN'],[-20.,0.],atol=1e-12)
        with np.load(output/'solution.npz',allow_pickle=False) as data:
            exact_u=data['region_0_interior_u'].copy(); exact_s=data['region_0_interior_stress'].copy()
        pts=output/'points.csv';np.savetxt(pts,model['regions'][0]['interior_points'],delimiter=',',header='x,y',comments='')
        cmd=[sys.executable,str(ROOT/'evaluate_fields.py'),str(output/'solution.npz'),str(pts),'--out',str(output/'reevaluated')]
        result=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8')
        assert result.returncode==0,(result.stdout,result.stderr)
        with np.load(output/'reevaluated/fields.npz',allow_pickle=False) as data:
            np.testing.assert_allclose(data['u'],exact_u,atol=1e-12)
            np.testing.assert_allclose(data['stress'],exact_s,atol=1e-8)
        return 'saved gravity/material state, body-force resultant and CLI interior reevaluation agree'
    with threadpool_limits(limits=1):
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            check(f'volume oracle {state}',lambda d=d,s=state:volume_case(d,s))
            for joined in [False,True]:
                name=f'{state}_'+('two_layer' if joined else 'column')
                model=column_model(d,state,joined=joined)
                check(name,lambda m=model,n=name:column_case(m,n))
            model=column_model(d,state,shift=np.arange(1,d+1)*1e6)
            check(f'translated {state}',lambda m=model,n=state:column_case(m,n+'_translated'))
        for d,state in [(2,'plane_strain'),(3,'three_dimensional')]:
            def refinement(d=d,state=state):
                rows=[column_case(column_model(d,state,n=n,order=0),f'{state}_constant_n{n}') for n in [2,4]]
                assert rows[-1]['displacement_max_error_m']<rows[0]['displacement_max_error_m']
                assert rows[-1]['stress_max_error_kPa']<rows[0]['stress_max_error_kPa']
                return rows
            check('constant mesh convergence '+state,refinement)
        check('gamma zero exact compatibility',zero_case)
        check('invalid gravity inputs',invalid_case)
        check('default gravity direction',default_direction)
        check('gravity output and CLI roundtrip',io_roundtrip)
        pools=threadpool_info()
    report=dict(phase='P1',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',
                verified_at=datetime.now(timezone.utc).isoformat(),cases=cases,
                source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),
                process_peak_working_set_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__': raise SystemExit(main())
