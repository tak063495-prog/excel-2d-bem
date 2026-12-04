"""P6 transactional history, zero-source work, restart and saved-field checks."""
import contextlib,copy,io,json,subprocess,sys,time
from pathlib import Path
from unittest.mock import patch
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.elastoplastic import NonlinearError
from elasticbem.io import save
from verify_elastoplastic import affine_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P6/history'


def run():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();cases=[]
    model,_=affine_model(2,'plane_strain');model['adaptive_support']=dict(enabled=True,max_cells=20,audit_samples=4,response_samples=8)
    model['load_steps']=[.25,.1,.3];solver=AdaptiveSolver(model);state=solver.initial_state()
    assert not solver.problem.sources(state.current,0)
    original=state.fingerprint()
    for factor in model['load_steps']:
        before=state.fingerprint();trial=solver.trial(factor,state);assert state.fingerprint()==before
        state=solver.commit(state,trial)
        assert trial.report['fixed_cells']==1 and trial.report['monitor']['maximum_independent_yield_indicator']<.01
        assert len(trial.report['spatial_iterations'])==1
    assert solver.initial_state().fingerprint()==original
    cases.append(dict(test='plastic loading, unloading and reloading preserve all accepted parents',status='PASS'))
    serialized=state.to_dict();(OUT/'checkpoint.json').write_text(json.dumps(serialized,indent=2),encoding='utf-8')
    resumed=AdaptiveSolver(model);restored=resumed.restore(serialized);assert restored.fingerprint()==state.fingerprint()
    left=solver.trial(.35,state);right=resumed.trial(.35,restored)
    assert left.candidate.fingerprint()==right.candidate.fingerprint()
    tampered=copy.deepcopy(serialized);tampered['work'][-1]+=1
    try:resumed.restore(tampered)
    except ValueError:pass
    else:raise AssertionError('Tampered work ledger accepted.')
    cases.append(dict(test='restart and next trial bitwise equal, tampered ledger rejected',status='PASS'))
    before=state.fingerprint()
    with patch.object(solver,'_monitor',side_effect=RuntimeError('injected integration failure')):
        regions,u,t,report=solver.solve_path([.4],state)
    assert not report['converged'] and report['accepted_factors']==list(state.factors)
    assert report['failure']['accepted_history_preserved'] and state.fingerprint()==before
    assert 'not collapse' in report['failure']['classification']
    cases.append(dict(test='late integration failure retains last accepted history and fields',status='PASS'))
    limited=copy.deepcopy(model);limited['adaptive_support']['max_cells']=1
    failed=AdaptiveSolver(limited);virgin=failed.initial_state();fp=virgin.fingerprint()
    _,_,_,report=failed.solve_path([.25])
    assert report['error_code']=='ADAPTIVE_LIMIT' and virgin.fingerprint()==fp and report['accepted_factors']==[]
    cases.append(dict(test='support budget failure retains virgin state and is not collapse',status='PASS'))
    # Exercise the real writer with a previously computed solve result. This
    # avoids running the same nonlinear path solely for I/O verification.
    regions=solver.problem.export_regions(state.current);u,t=solver.problem.boundary_fields(state.current)
    for k,r in enumerate(regions):
        r['adaptive_history']=state;r['adaptive_points']=solver.problem._cell_points(solver.problem.region_cells[k])
        r['adaptive_point_ids']=[s['id'] for s in state.model['regions'][k]['plastic_support']]
    report=dict(converged=True,error_code='OK',accepted_factors=list(state.factors))
    with patch('elasticbem.io.solve_model',return_value=(regions,u,t,report)),contextlib.redirect_stdout(io.StringIO()):assert save(model,OUT/'saved')==0
    with np.load(OUT/'saved/solution.npz',allow_pickle=False) as z:
        assert json.loads(str(z['adaptive_history_json']))['fingerprint']==state.fingerprint()
        assert z['region_0_plastic_state_points'].shape==(1,2) and len(z['region_0_plastic_point_ids'])==1
        expected_u=z['region_0_interior_u'].copy();expected_s=z['region_0_interior_stress'].copy()
    np.savetxt(OUT/'points.csv',[[.5,.5]],delimiter=',',header='x,y',comments='')
    result=subprocess.run([sys.executable,str(ROOT/'evaluate_fields.py'),str(OUT/'saved/solution.npz'),str(OUT/'points.csv'),'--out',str(OUT/'postprocessed')],capture_output=True,text=True)
    assert result.returncode==0,result.stdout+result.stderr
    with np.load(OUT/'postprocessed/fields.npz',allow_pickle=False) as z:
        np.testing.assert_allclose(z['u'],expected_u,atol=1e-12,rtol=1e-9);np.testing.assert_allclose(z['stress'],expected_s,atol=1e-7,rtol=1e-9)
    cases.append(dict(test='NPZ immutable history and separate saved-field evaluation agree',status='PASS'))
    result=dict(status='PASS',cases=cases,seconds=time.perf_counter()-start)
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result),flush=True)


if __name__=='__main__':
    with threadpool_limits(1):run()
