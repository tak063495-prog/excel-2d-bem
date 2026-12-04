"""P4 post-regression audit: intercell coupling and field side ambiguity."""
import contextlib,hashlib,io,json,platform,subprocess,sys,time,traceback,warnings
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import psutil
from threadpoolctl import threadpool_limits
from elasticbem import fields
from elasticbem.elastoplastic import DenseElastoplasticProblem
from verify_elastoplastic import affine_model,mixed_model,oracle,oracle_plane_stress,PlasticState

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P4/cell_audit'

def run(state):
    model,epsilon=affine_model(2,state)
    model['regions'][0]['plastic_support']=[dict(vertices=[[a,0],[b,0],[b,1],[a,1]]) for a,b in [(0.,.5),(.5,1.)]]
    (OUT/(state+'.json')).write_text(json.dumps(model,indent=2),encoding='utf-8')
    problem=DenseElastoplasticProblem(model);parent=problem.initial_state();expected=PlasticState();maximum=0.
    for factor in model['load_steps']:
        trial=problem.trial(factor,parent);parent=problem.commit(parent,trial)
        p=problem.bindings[0][2];full=np.zeros((3,3));full[:2,:2]=epsilon*factor
        if state=='plane_stress':stress,full[2,2]=oracle_plane_stress(full[:2,:2],p,expected)
        else:stress=oracle(p.elastic.stress(full-expected.plastic_strain),p)
        from verify_constitutive_mc import compliance
        expected=PlasticState(full,full-compliance(stress,p),stress,step=expected.step+1)
        for accepted in parent.plastic_states:
            error=float(np.linalg.norm(accepted.stress-stress)/max(np.linalg.norm(stress),1.))
            assert error<1e-6,error;maximum=max(maximum,error)
    regions=problem.export_regions(parent);u,t=problem.boundary_fields(parent);r=regions[0]
    points=np.array([[.25,.4],[.75,.6]])
    uv,sv,reports=fields(points,r['mesh'],r['mat'],u[0],t[0])
    assert all(p['converged'] for p in reports),reports
    np.testing.assert_allclose(uv,points@(epsilon*parent.factor).T,atol=1e-8,rtol=0)
    np.testing.assert_allclose(sv,np.broadcast_to(expected.stress,sv.shape),atol=1e-3,rtol=0)
    with warnings.catch_warnings(record=True):
        uf,sf,checks=fields([[.5,.4]],r['mesh'],r['mat'],u[0],t[0])
    assert checks[0]['error_code']=='AMBIGUOUS_SUPPORT_FACE' and checks[0]['displacement_available']
    assert not checks[0]['converged'] and np.isnan(sf).all()
    np.testing.assert_allclose(uf,[[.5,.4]]@(epsilon*parent.factor).T,atol=1e-8,rtol=0)
    return dict(maximum_relative_stress_error=maximum,steps=len(parent.factors),cells=2,interface_stress_explicitly_unavailable=True)

def failed_path():
    from elasticbem.io import save
    model=mixed_model('plane_strain');model['load_steps']=[0.,1.];model['nonlinear']=dict(maxiter=1)
    for bc in model['regions'][1]['boundary_conditions']:
        if bc['type']==['u','t'] and bc['values'][0]!=0:bc['type']=['u','u'];bc['values'][1]=.01
    problem=DenseElastoplasticProblem(model)
    regions,u,t,report=problem.solve_path(model['load_steps'])
    assert not report['converged'] and report['error_code']=='NONLINEAR_LIMIT',report
    assert report['accepted_factors']==[0.] and report['failure']['accepted_history_preserved']
    assert report['failure']['classification']=='UNDETERMINED; not collapse'
    accepted=regions[0]['coupled_history'];fresh=problem.commit(problem.initial_state(),problem.trial(0.,problem.initial_state()))
    assert accepted.fingerprint()==fresh.fingerprint()
    folder=OUT/'failed_output'
    with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):assert save(model,folder)==2
    with np.load(folder/'solution.npz',allow_pickle=False) as data:
        assert float(data['load_factor'])==0.
        assert problem.restore(json.loads(str(data['plastic_history_json']))).fingerprint()==accepted.fingerprint()
        for k in range(2):
            np.testing.assert_array_equal(data[f'region_{k}_u'],u[k]);np.testing.assert_array_equal(data[f'region_{k}_t'],t[k])
    _,_,_,physical=problem.solve_path([0.,.01])
    assert physical['error_code']=='PHYSICAL_RESIDUAL_UNMET' and physical['accepted_factors']==[0.],physical
    return dict(last_accepted_factor=0.,failed_factor=1.,error_code=report['error_code'],saved_fields_exactly_accepted=True,
                independent_force_rejection=physical['failure']['detail'])

def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    with threadpool_limits(1):
        for state,action in [('plane_strain',lambda:run('plane_strain')),('plane_stress',lambda:run('plane_stress')),('failed path output',failed_path)]:
            start=time.perf_counter()
            try:row=dict(test=state,status='PASS',detail=action())
            except Exception:row=dict(test=state,status='FAIL',traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    result=dict(phase='P4 post-regression cell audit',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
