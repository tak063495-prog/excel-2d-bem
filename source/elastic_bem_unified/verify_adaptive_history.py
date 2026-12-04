"""P6 transactional history, zero-source work, restart and saved-field checks."""
import contextlib,copy,io,json,subprocess,sys,time
from pathlib import Path
from unittest.mock import patch
import numpy as np
from types import SimpleNamespace
from threadpoolctl import threadpool_limits
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.elastoplastic import NonlinearError
from elasticbem.io import save
from elasticbem.plastic_integrals import source_fields as reference_source_fields
from verify_elastoplastic import affine_model
from verify_gravity import column_model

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
    a,b=solver._monitor(solver.problem,state.frames)
    with patch.object(solver,'_fields',side_effect=AssertionError('Identical monitor unnecessarily reintegrated.')):
        c,d=solver._monitor(solver.problem,state.frames)
    np.testing.assert_array_equal(a,c);assert b==d;c[:]=123.;d['evaluated_points']=-1
    e,f=solver._monitor(solver.problem,state.frames);np.testing.assert_array_equal(a,e);assert b==f
    cases.append(dict(test='identical-path monitor cache is deterministic and returns isolated copies',status='PASS'))
    serialized=state.to_dict();(OUT/'checkpoint.json').write_text(json.dumps(serialized,indent=2),encoding='utf-8')
    resumed=AdaptiveSolver(model);restored=resumed.restore(serialized);assert restored.fingerprint()==state.fingerprint()
    left=solver.trial(.35,state);right=resumed.trial(.35,restored)
    assert left.candidate.fingerprint()==right.candidate.fingerprint()
    extended=solver.problem.trial(.4,left.candidate.current);path=left.candidate.frames+(extended.candidate,)
    solver.problem._adaptive_monitor_cache=None
    with patch.object(solver,'_fields',wraps=solver._fields) as calls:
        cached_indicator,cached_report=solver._monitor(solver.problem,path)
        assert calls.call_count==1,calls.call_count
    solver.problem._adaptive_monitor_cache=None;solver.problem._adaptive_monitor_frame_cache=None
    fresh_indicator,fresh_report=solver._monitor(solver.problem,path)
    np.testing.assert_array_equal(cached_indicator,fresh_indicator);assert cached_report==fresh_report
    cases.append(dict(test='extended-path numeric field reuse skips only old integrations, full material-history monitor bitwise equal fresh',status='PASS'))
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
    def incorrect_reference(*args,**kwargs):return SimpleNamespace(stress=reference_source_fields(*args,**kwargs).stress+1.)
    with patch('elasticbem.adaptive_problem.source_fields',side_effect=incorrect_reference):
        _,_,_,failed_reference=solver.solve_path([.4],state)
    assert failed_reference['error_code']=='INDEPENDENT_SOURCE_UNMET' and failed_reference['accepted_factors']==list(state.factors)
    assert state.fingerprint()==before and failed_reference['failure']['accepted_history_preserved']
    cases.append(dict(test='independent P2 disagreement rejects physical candidate and retains accepted state',status='PASS'))
    for target,code in [('elasticbem.adaptive_support.refine_cell','ADAPTIVE_GEOMETRY_UNMET'),('elasticbem.adaptive_support.align_boundary','ADAPTIVE_GEOMETRY_UNMET'),('elasticbem.adaptive_support.AdaptiveProblem','ADAPTIVE_REPLAY_GEOMETRY_UNMET')]:
        with patch(target,side_effect=ValueError('injected candidate geometry failure')):
            _,_,_,geometry_failure=solver.solve_path([.4],state)
        assert geometry_failure['error_code']==code and geometry_failure['accepted_factors']==list(state.factors)
        assert state.fingerprint()==before and geometry_failure['failure']['accepted_history_preserved']
    cases.append(dict(test='generated support/boundary/replay geometry errors retain accepted fields and history',status='PASS'))
    limited=copy.deepcopy(model);limited['adaptive_support']['max_cells']=1
    failed=AdaptiveSolver(limited);virgin=failed.initial_state();fp=virgin.fingerprint()
    _,_,_,report=failed.solve_path([.25])
    assert report['error_code']=='ADAPTIVE_LIMIT' and virgin.fingerprint()==fp and report['accepted_factors']==[]
    cases.append(dict(test='support budget failure retains virgin state and is not collapse',status='PASS'))
    missed=column_model(2,'plane_strain');missed['regions'][0]['material'].update(model='mohr_coulomb',c=2.,phi_deg=0.,psi_deg=0.)
    missed['adaptive_support']=dict(enabled=True,max_cells=1,audit_samples=4,response_samples=8)
    watch=AdaptiveSolver(missed);initial=watch.initial_state();fixed=watch.problem.trial(.5,initial.current)
    assert all(s.equivalent_plastic_strain<1e-14 for s in fixed.candidate.plastic_states)
    indicators,monitor=watch._monitor(watch.problem,initial.frames+(fixed.candidate,))
    assert max(indicators)>.01 and monitor['maximum_independent_yield_indicator']>.01
    _,_,_,rejected=watch.solve_path([.5]);assert rejected['error_code']=='ADAPTIVE_LIMIT' and rejected['accepted_factors']==[]
    cases.append(dict(test='independent off-center monitor rejects a center-elastic missed plastic zone',status='PASS',monitor=monitor))
    # Force a source-only subdivision after unloading. Replaying just the
    # current load as virgin material would lose plastic strain in new points.
    source_only=copy.deepcopy(model);source_only['adaptive_support']['align_boundary']=False
    replay=AdaptiveSolver(source_only);refined,records=replay._refined_model(solver.problem,[0])
    fine,frames,work,_=replay._replay(refined,state.factors,solver.problem.boundary_bundle)
    assert fine.A is solver.problem.A and frames[-1].factors==state.factors
    central=next(j for j,s in enumerate(refined['regions'][0]['plastic_support']) if s['id']==state.model['regions'][0]['plastic_support'][0]['id'])
    np.testing.assert_allclose(fine._cell_points([central])[0],solver.problem._cell_points([0])[0],atol=1e-13,rtol=0)
    for frame,old_frame in zip(frames,state.frames):
        for s in frame.plastic_states:
            assert s.step==old_frame.plastic_states[0].step
            np.testing.assert_allclose(s.plastic_strain,old_frame.plastic_states[0].plastic_strain,atol=1e-11,rtol=1e-7)
    np.testing.assert_allclose(work,state.work,atol=1e-9,rtol=1e-7)
    assert len(frames[-1].plastic_states)==3 and all(np.linalg.norm(s.plastic_strain)>0 for s in frames[2].plastic_states)
    cases.append(dict(test='new points replay all accepted loads and unloading, old ID/location retained, unchanged elastic LU reused',status='PASS'))
    with patch('elasticbem.adaptive_support.AdaptiveProblem',side_effect=AssertionError('Identical replay grid rebuilt.')),patch.object(fine,'trial',side_effect=AssertionError('Identical physical frame solved twice.')):
        same,same_frames,same_work,_=replay._replay(refined,state.factors,solver.problem.boundary_bundle)
    assert same is fine and same_work==work and [s.fingerprint() for s in same_frames]==[s.fingerprint() for s in frames]
    continued,path,ledger,_=replay._replay(refined,state.factors+(.35,),solver.problem.boundary_bundle)
    fresh=AdaptiveSolver(source_only);reference,reference_path,reference_ledger,_=fresh._replay(refined,state.factors+(.35,),solver.problem.boundary_bundle)
    assert continued is fine and ledger==reference_ledger and [s.fingerprint() for s in path]==[s.fingerprint() for s in reference_path]
    altered=copy.deepcopy(refined);altered['regions'][0]['material']['c']+=1
    with patch('elasticbem.adaptive_support.AdaptiveProblem',side_effect=RuntimeError('expected replay cache miss')):
        try:replay._replay(altered,state.factors,solver.problem.boundary_bundle)
        except RuntimeError as exc:assert str(exc)=='expected replay cache miss'
        else:raise AssertionError('Changed material reused a stale replay grid.')
    cases.append(dict(test='exact replay-prefix reuse and continuation bitwise equal fresh replay, changed model invalidates cache',status='PASS'))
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
