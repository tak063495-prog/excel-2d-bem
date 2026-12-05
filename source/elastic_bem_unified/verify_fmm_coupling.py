"""P7 dense/independent-volume vs FMM accepted histories and failure guards."""
import copy,hashlib,json,platform,sys,time,traceback
from pathlib import Path
from unittest.mock import patch
import numpy as np
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem import solve_model
from elasticbem.elastoplastic import DenseElastoplasticProblem
from elasticbem.fmm_elastoplastic import FMMElastoplasticProblem,_DirectBoundary
from verify_elastoplastic import affine_model,mixed_model
from verify_gravity import column_model
from verify_reduced_volume3d import VolumeReference

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P7/coupling'


def relative(a,b,floor=1e-12):return float(np.linalg.norm(np.asarray(a)-b)/max(np.linalg.norm(b),floor))


def fmm_model(model):
    model=copy.deepcopy(model);model['solver']['backend']='fmm';model['nonlinear']=dict(method='reduced_fmm')
    return model


def compare(model,name,volume=False):
    folder=OUT/name;folder.mkdir(parents=True,exist_ok=True)
    (folder/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
    start=time.perf_counter();reference=VolumeReference(model) if volume else DenseElastoplasticProblem(model)
    problem=FMMElastoplasticProblem(fmm_model(model));setup=time.perf_counter()-start
    a=reference.initial_state();b=problem.initial_state();steps=[];maximum=dict(boundary=0.,stress=0.,plastic_strain=0.)
    for number,factor in enumerate(model['load_steps']):
        ra=reference.trial(factor,a);a=reference.commit(a,ra)
        before=b.fingerprint();rb=problem.trial(factor,b);assert before==b.fingerprint();b=problem.commit(b,rb)
        maximum['boundary']=max(maximum['boundary'],relative(b.boundary_unknown,a.boundary_unknown))
        for aa,bb in zip(b.plastic_states,a.plastic_states):
            maximum['stress']=max(maximum['stress'],relative(aa.stress,bb.stress,1.))
            maximum['plastic_strain']=max(maximum['plastic_strain'],relative(aa.plastic_strain,bb.plastic_strain))
        assert max(maximum.values())<1e-6,maximum
        (folder/f'step{number}.json').write_text(json.dumps(dict(reference=a.to_dict(),fmm=b.to_dict()),indent=2),encoding='utf-8',newline='\n')
        steps.append(dict(factor=factor,direct=ra.report,fmm=rb.report,errors=dict(maximum)))
        print(json.dumps(dict(progress=name,factor=factor,errors=maximum)),flush=True)
    restored=problem.restore(json.loads(json.dumps(b.to_dict())));assert restored.fingerprint()==b.fingerprint()
    p=problem.plastic_vector(b.plastic_states);rng=np.random.default_rng(839);v=rng.normal(size=problem.np);v/=np.linalg.norm(v);h=2e-7
    _,_,_,J=problem.reduced_residual(p,1.15,b,1e-13,True)
    fd=(problem.reduced_residual(p+h*v,1.15,b)[0]-problem.reduced_residual(p-h*v,1.15,b)[0])/(2*h)
    tangent=relative(J@v,fd,1e-8);assert tangent<1e-5,tangent
    return dict(reference='independent direct volume source maps' if volume else 'P4 full monolithic surface reference',
                setup_seconds=setup,maximum_relative_difference=maximum,steps=steps,tangent_error=tangent,
                accepted_restart_bitwise=True,sources=[dict(u=u.stats(),strain=e.stats()) for k,ids,u,e in problem.source_actions])


def faults():
    model,_=affine_model(2,'plane_strain');problem=FMMElastoplasticProblem(fmm_model(model))
    old=problem.commit(problem.initial_state(),problem.trial(.25,problem.initial_state()));before=old.fingerprint();rows=[]
    injections=[('far action','elasticbem.source_fmm.SourceFMM.far',RuntimeError('injected far failure'),'FMM_ACTION_UNMET'),
                ('late source','elasticbem.elastoplastic.source_displacement',RuntimeError('injected final direct failure'),'PHYSICAL_QUADRATURE_UNMET')]
    for name,target,error,code in injections:
        with patch(target,side_effect=error):
            regions,u,t,report=problem.solve_path([.5],old)
        assert not report['converged'] and report['error_code']==code,report
        assert before==old.fingerprint()==regions[0]['coupled_history'].fingerprint()
        assert report['accepted_factors']==[.25] and 'UNDETERMINED' in report['failure']['classification']
        rows.append(dict(test=name,code=code,parent_unchanged=True))
    original=_DirectBoundary.apply_split
    def corrupt(self,t,u):
        displacement,traction=original(self,t,u)
        return displacement+.01,traction
    with patch.object(_DirectBoundary,'apply_split',corrupt):regions,u,t,report=problem.solve_path([.5],old)
    assert report['error_code']=='PHYSICAL_RESIDUAL_UNMET' and before==old.fingerprint(),report
    rows.append(dict(test='independent boundary catches corrupted final action',parent_unchanged=True))
    # A support-only refinement shares A/boundary trees, rebuilds Q/R and L.
    changed=fmm_model(model);changed['regions'][0]['plastic_support']=[dict(vertices=[[a,0],[b,0],[b,1],[a,1]]) for a,b in [(0.,.5),(.5,1.)]]
    with patch('elasticbem.fmm_elastoplastic.build',side_effect=AssertionError('reassembled unchanged boundary')):
        cached=FMMElastoplasticProblem(changed,boundary_bundle=problem.boundary_bundle)
    assert cached.regions[0]['op'] is problem.regions[0]['op']
    assert cached.Q is not problem.Q and cached.R is not problem.R and cached.L.shape!=problem.L.shape
    reference=FMMElastoplasticProblem(changed)
    rng=np.random.default_rng(42);v=rng.normal(size=cached.np)
    np.testing.assert_array_equal(cached.Q@v,reference.Q@v);np.testing.assert_array_equal(cached.R@v,reference.R@v)
    for change in ('material','boundary','accuracy'):
        bad=copy.deepcopy(changed)
        if change=='material':bad['regions'][0]['material']['E']*=2
        elif change=='boundary':bad['regions'][0]['boundary_conditions'][0]['values'][0][0]+=.001
        else:bad['solver']['theta']=.2
        try:FMMElastoplasticProblem(bad,boundary_bundle=problem.boundary_bundle)
        except ValueError:pass
        else:raise AssertionError('Changed boundary model reused old A.')
    try:problem.commit(old,problem.trial(.1,problem.initial_state()))
    except ValueError:pass
    else:raise AssertionError('Stale FMM history accepted.')
    spec=fmm_model(model);spec['load_steps']=[.25,.5]
    regions,u,t,report=solve_model(spec);assert report['converged'] and report['coupling']=='reduced_fmm'
    return dict(faults=rows,boundary_reuse_and_invalidation=True,stale_history_rejected=True,public_dispatch=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[];start=time.perf_counter();three='--3d' in sys.argv
    def check(name,fn):
        now=time.perf_counter()
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-now;cases.append(row);print(json.dumps(row),flush=True)
    with threadpool_limits(1):
        if three:
            model,_=affine_model(3,'three_dimensional');model['regions'][0]['material'].update(phi_deg=25.,psi_deg=10.)
            model['load_steps']=[.25,.75,.35]
            check('3D nonassociated independent volume coupling',lambda:compare(model,'nonassociated_volume3d',True))
        else:
            for state in ('plane_strain','plane_stress'):
                for mixed in (False,True):
                    model=mixed_model(state) if mixed else affine_model(2,state)[0]
                    name=state+('_mixed' if mixed else '_uniform');check(name,lambda m=model,n=name:compare(m,n))
                model=column_model(2,state);spec=model['regions'][0];spec['material'].update(model='mohr_coulomb',c=2. if state=='plane_strain' else 1e6,phi_deg=0.,psi_deg=0.)
                spec['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,1],[0,1]])];model['load_steps']=[.25,.5,.75,1.]
                check(state+' gravity',lambda m=model,n=state:compare(m,n+'_gravity'))
            check('fault injection and cache ownership',faults)
        pools=threadpool_info()
    report=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,seconds=time.perf_counter()-start,
                source_sha256_lf={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                python=platform.python_version(),blas=pools)
    (OUT/('report3d.json' if three else 'report2d.json')).write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    return int(report['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
