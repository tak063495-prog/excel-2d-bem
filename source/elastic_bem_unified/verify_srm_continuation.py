"""P8 displacement continuation against an independent constrained-column oracle."""
import hashlib,json,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_continuation import displacement_trial
from verify_parallel_benchmark import column

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'continuation'

def reference(F):
    E=30000.;nu=.3;c=2./F;v=-10.;H=v+2*c;K=E/(3*(1-2*nu));mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    strain=(v+4*c/3)/K;ep=strain-(v-2*nu*H)/E;top=(-10.+2*mu*ep)/(lam+2*mu)
    return top,np.diag([H,v,H]),np.diag([-ep/2,ep,-ep/2])

def run():
    solver=StrengthReduction(column(2.),.5);state=solver.initial_state()
    for kind,f in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:
        state,report=solver.advance(kind,f,state);assert report['converged']
    steps=[];old=None
    for F in [2.,4.]:
        top,stress,ep=reference(F);before=state.fingerprint();trial=displacement_trial(solver,state,'constrained_column',[.37,1.],1,top)
        assert state.fingerprint()==before;old=state;state=solver.commit(state,trial);actual=state.current.coupled.plastic_states[0]
        assert abs(state.current.strength_factor-F)/F<1e-8
        np.testing.assert_allclose(actual.stress,stress,atol=1e-8,rtol=1e-8);np.testing.assert_allclose(actual.plastic_strain,ep,atol=1e-10,rtol=1e-8)
        assert solver.restore(json.loads(json.dumps(state.to_dict()))).fingerprint()==state.fingerprint()
        steps.append(dict(reference_F=F,actual_F=state.current.strength_factor,reference_displacement=top,checks=trial.report))
    guards=[]
    for name,fn in [('prescribed_component',lambda:displacement_trial(solver,state,'constrained_column',[.37,0.],1,-.001)),('interior_point',lambda:displacement_trial(solver,state,'constrained_column',[.37,.9],1,-.001)),('stale_parent',lambda:solver.commit(old,steps and trial))]:
        # A trial can be committed again to the same immutable parent; use the
        # already advanced state to test the actual stale-parent condition.
        if name=='stale_parent':fn=lambda:solver.commit(state,trial)
        try:fn()
        except ValueError:guards.append(name)
        else:raise AssertionError(name)
    return dict(steps=steps,guards=guards,scope='Independent fixed-cell column oracle; no spatial/Fs/collapse claim',accepted=state.to_dict())

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:report=dict(status='PASS',detail=run())
        except Exception:report=dict(status='FAIL',traceback=traceback.format_exc())
    report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='detail'}),flush=True)
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
