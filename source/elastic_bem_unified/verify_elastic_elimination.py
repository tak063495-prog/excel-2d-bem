"""P5 full vs reduced LU / matrix-free inverse and semismooth Jv regression."""
import contextlib,copy,hashlib,io,json,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
from unittest.mock import patch
import numpy as np
import psutil
from scipy.sparse.linalg import LinearOperator
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem import solve_model
from elasticbem.io import save
from elasticbem.elastoplastic import DenseElastoplasticProblem,NonlinearError
from elasticbem.elastic_elimination import ReducedElastoplasticProblem
from verify_elastoplastic import affine_model,mixed_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P5'

def relative(a,b,floor=1e-12):return float(np.linalg.norm(np.asarray(a)-b)/max(np.linalg.norm(b),floor))

def comparison(model,name):
    (OUT/'inputs'/f'{name}.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
    start=time.perf_counter();full=DenseElastoplasticProblem(model);full_assembly=time.perf_counter()-start
    factors=model['load_steps'];expected=[];parent=full.initial_state()
    for factor in factors:
        before=parent.fingerprint();trial=full.trial(factor,parent);assert parent.fingerprint()==before
        parent=full.commit(parent,trial);expected.append(parent)
    results=[]
    for method in ['reduced_lu','reduced_matrix_free']:
        spec=copy.deepcopy(model);spec['nonlinear']=dict(method=method)
        start=time.perf_counter()
        # 3D uses the already certified fixed source maps; A and its action,
        # inverse and strain map are rebuilt. Both modes assemble fresh sources
        # in 2D, and the immutable source-cache signature is tested separately.
        problem=ReducedElastoplasticProblem(spec,fixed_sources=full if model['dimension']==3 else None)
        assembly=time.perf_counter()-start;parent=problem.initial_state();maximum=dict(boundary=0.,stress=0.,history=0.);steps=[]
        assert (isinstance(problem.A,LinearOperator))==(method=='reduced_matrix_free')
        for factor,reference in zip(factors,expected):
            before=parent.fingerprint();trial=problem.trial(factor,parent);assert parent.fingerprint()==before
            parent=problem.commit(parent,trial);steps.append(trial.report)
            maximum['boundary']=max(maximum['boundary'],relative(parent.boundary_unknown,reference.boundary_unknown))
            for actual,ref in zip(parent.plastic_states,reference.plastic_states):
                maximum['stress']=max(maximum['stress'],relative(actual.stress,ref.stress,1.))
                maximum['history']=max(maximum['history'],relative(actual.plastic_strain,ref.plastic_strain))
            assert max(maximum.values())<1e-6,maximum
        restart=problem.restore(json.loads(json.dumps(parent.to_dict())))
        a=problem.trial(.8,parent);b=problem.trial(.8,restart)
        assert a.candidate.fingerprint()==b.candidate.fingerprint()
        # Frozen accepted history permits a tangent check at the same load
        # branch; no update from a perturbed evaluation is ever committed.
        p=problem.plastic_vector(parent.plastic_states)
        residual,_,_,J=problem.reduced_residual(p,1.15,parent,1e-13,True)
        rng=np.random.default_rng(20261204);v=rng.normal(size=problem.np);v/=np.linalg.norm(v)
        h=2e-7
        fd=(problem.reduced_residual(p+h*v,1.15,parent)[0]-problem.reduced_residual(p-h*v,1.15,parent)[0])/(2*h)
        tangent_error=relative(J@v,fd,1e-8);assert tangent_error<1e-5,tangent_error
        assert parent.fingerprint()==restart.fingerprint()
        assert problem.factorizations==(1 if method=='reduced_lu' else 0)
        results.append(dict(method=method,assembly_seconds=assembly,maximum_relative_difference=maximum,
                            tangent_directional_relative_error=tangent_error,steps=steps,elastic_inverse_calls=len(problem.inner_log),
                            factorizations=problem.factorizations,inner_rtol_values=sorted(set(r['rtol'] for r in problem.inner_log))))
    return dict(full_assembly_seconds=full_assembly,source_reuse=model['dimension']==3,results=results)

def failure_and_io():
    records=[]
    for method in ['reduced_lu','reduced_matrix_free']:
        model,_=affine_model(2,'plane_strain');model['nonlinear']=dict(method=method);model['load_steps']=[.25,.5]
        problem=ReducedElastoplasticProblem(model);initial=problem.initial_state();old=problem.commit(initial,problem.trial(.25,initial));before=old.fingerprint()
        with patch('elasticbem.elastoplastic.source_displacement',side_effect=RuntimeError('injected late source failure')):
            regions,u,t,report=problem.solve_path([.5],old)
        assert not report['converged'] and report['error_code']=='PHYSICAL_QUADRATURE_UNMET',report
        assert old.fingerprint()==before==regions[0]['coupled_history'].fingerprint()
        assert report['accepted_factors']==[.25]
        try:problem.commit(old,problem.trial(.1,initial))
        except ValueError:pass
        else:raise AssertionError('Reduced stale trial accepted.')
        folder=OUT/'io'/method
        with contextlib.redirect_stdout(io.StringIO()):assert save(model,folder)==0
        with np.load(folder/'solution.npz',allow_pickle=False) as data:
            restored=problem.restore(json.loads(str(data['plastic_history_json'])));assert restored.factor==.5
        # Actual inner-limit failure: retain a nonzero accepted history.
        if method=='reduced_matrix_free':
            problem.inner_maxiter=1
            with patch('elasticbem.elastic_elimination.gmres',return_value=(np.zeros(problem.n),1)):
                _,_,_,failed=problem.solve_path([.7],old)
            assert failed['error_code']=='INNER_ELASTIC_UNMET' and old.fingerprint()==before
        records.append(dict(method=method,rollback=True,stale_rejected=True,saved_restart=True))
    return records

def cache_and_input():
    model,_=affine_model(2,'plane_strain');base=DenseElastoplasticProblem(model)
    cached=ReducedElastoplasticProblem(model,fixed_sources=base)
    np.testing.assert_array_equal(base.Q,cached.Q);np.testing.assert_array_equal(base.R,cached.R)
    assert not np.shares_memory(base.Q,cached.Q)
    different=copy.deepcopy(model);different['regions'][0]['material']['nu']=.25
    try:ReducedElastoplasticProblem(different,fixed_sources=base)
    except ValueError:pass
    else:raise AssertionError('Different model reused source maps.')
    bad=copy.deepcopy(model);bad['nonlinear']=dict(method='misspelled')
    try:solve_model(bad)
    except ValueError:pass
    else:raise AssertionError('Unknown nonlinear method silently ignored.')
    # Same accepted strain can be continued by a different fixed-block solver.
    state=base.commit(base.initial_state(),base.trial(.25,base.initial_state()))
    restored=cached.restore(state.to_dict());assert restored.fingerprint()==state.fingerprint()
    return 'source-copy/signature validation and cross-method accepted-history restore passed'

def main():
    (OUT/'inputs').mkdir(parents=True,exist_ok=True);cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    with threadpool_limits(1):
        for state in ['plane_strain','plane_stress']:
            model,_=affine_model(2,state);check('uniform '+state,lambda m=model,s=state:comparison(m,'uniform_'+s))
            model=mixed_model(state);check('mixed '+state,lambda m=model,s=state:comparison(m,'mixed_'+s))
            model,_=affine_model(2,state)
            model['regions'][0]['plastic_support']=[dict(vertices=[[a,0],[b,0],[b,1],[a,1]]) for a,b in [(0.,.5),(.5,1.)]]
            check('two cells '+state,lambda m=model,s=state:comparison(m,'cells_'+s))
        if '--quick' not in sys.argv:
            model,_=affine_model(3,'three_dimensional');model['load_steps']=[.25,.6,1.,.5]
            check('3D fixed sources',lambda:comparison(model,'three_dimensional'))
        check('failures and output',failure_and_io);check('cache and input',cache_and_input)
        pools=threadpool_info()
    report=dict(phase='P5',scope='2D only' if '--quick' in sys.argv else '2D and 3D',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),verified_at=datetime.now(timezone.utc).isoformat(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    return int(report['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
