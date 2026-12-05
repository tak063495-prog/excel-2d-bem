"""Observe unchanged Newton iterates and test one-sided residual derivatives."""
import numpy as np
from relocate_case3 import HERE,read,write,digest,solver_provenance
from verify_srm_exploration import checked_srm
from elasticbem.strength_reduction import StrengthReduction


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    solved=checked_srm(read(base/'complementarity_retry/candidate.json'))
    out=base/'failed_global_tangent';out.mkdir(parents=True,exist_ok=False)
    write(out/'provenance.json',dict(**solver_provenance(__file__),input_hash=digest(base/'input.json'),parent_hash=digest(base/'accepted.json')))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw);p=solver.problem
    original=p.reduced_residual;observed=[];before=parent.fingerprint();F=solved.current.strength_factor
    def observe(*args,**kwargs):
        result=original(*args,**kwargs)
        if kwargs.get('jacobian',False) or (len(args)>4 and args[4]):
            observed.append(dict(q=np.asarray(args[0]).copy(),maximum=float(max(abs(result[0])))))
        return result
    p.reduced_residual=observe
    failure=None
    try:
        solver.trial_strength(F,parent)
        raise AssertionError('Previously failed original trial unexpectedly accepted.')
    except Exception as exc:
        if isinstance(exc,AssertionError):raise
        failure=dict(code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}))
    finally:p.reduced_residual=original
    assert parent.fingerprint()==before and failure['code']=='LINE_SEARCH_UNRESOLVED' and observed
    np.testing.assert_allclose(observed[-1]['maximum'],failure['detail']['residual_history'][-1],rtol=1e-9,atol=1e-14)
    fixed=parent.current.coupled;last=observed[-1]['q'];endpoint=p.plastic_vector(solved.current.coupled.plastic_states)
    rows=[]
    with solver._strength(F):
        for name,q in [('initial',observed[0]['q']),('failed',last),('certified_endpoint',endpoint)]:
            r,local,_,J=original(q,1.,fixed,jacobian=True);singular=np.linalg.svd(J,compute_uv=False)
            directions={}
            if np.linalg.norm(r)>1e-14:directions['newton']=np.linalg.solve(J,-r)
            if np.linalg.norm(endpoint-q)>1e-16:directions['to_certified_endpoint']=endpoint-q
            rng=np.random.default_rng(2726);v=rng.normal(size=p.np);directions['fixed_random']=v/np.linalg.norm(v)*max(np.linalg.norm(q),1e-5)
            tests=[]
            for label,d in directions.items():
                predicted=J@d
                for sign in (1.,-1.):
                    for h in (1e-2,1e-3,1e-4,1e-5):
                        a,_,_=original(q+sign*h*d,1.,fixed);fd=(a-r)/(sign*h);error=fd-predicted
                        cells=np.linalg.norm(error.reshape(-1,p.kp),axis=1);worst=int(np.argmax(cells))
                        tests.append(dict(direction=label,sign=sign,h=h,relative_derivative_error=float(np.linalg.norm(error)/max(np.linalg.norm(predicted),1e-30)),
                            worst_cell=worst,maximum_cell_derivative_error=float(max(cells)),
                            norm_merit_slope_prediction=float(r@predicted/max(r@r,1e-300)),
                            norm_merit_slope_observed=float(r@fd/max(r@r,1e-300)),
                            candidate_residual_norm=float(np.linalg.norm(a))))
            epsilon=p.epsilon_elastic+p.S@q;trial_gaps=[];return_gaps=[]
            for i,((_,_,par),state,t) in enumerate(zip(p.bindings,fixed.plastic_states,local)):
                from elasticbem.constitutive_mc import tensor
                strain=np.zeros(6);strain[p.eindices]=epsilon[3*i:3*(i+1)]
                trial=np.linalg.eigvalsh(par.elastic.stress(tensor(strain)-state.plastic_strain));returned=np.linalg.eigvalsh(t.state.stress)
                trial_gaps.append(float(min(np.diff(trial))/par.E));return_gaps.append(float(min(np.diff(returned))/par.E))
            rows.append(dict(point=name,maximum_residual=float(max(abs(r))),tangent_minimum_singular=float(singular[-1]),
                tangent_condition=float(singular[0]/max(singular[-1],1e-300)),active_faces=[t.active_faces for t in local],
                normalized_trial_principal_gaps=trial_gaps,normalized_returned_principal_gaps=return_gaps,tests=tests))
    assert parent.fingerprint()==before
    write(out/'iterates.json',dict(F=F,iterates=[dict(q=a['q'].tolist(),maximum=a['maximum']) for a in observed]))
    write(out/'report.json',dict(status='DIRECTIONAL_DIAGNOSTIC_COMPLETE',F=F,Fs=None,failure=failure,rows=rows,parent_preserved=True,
        scope='Algebraic residual rays at non-equilibrium Newton points and a certified root; intermediate ray states are not an equilibrium loading path. Directional mismatches require branch/roundoff analysis, not a collapse conclusion.'))
    for row in rows:
        test=[t for t in row['tests'] if t['direction']=='newton' and t['sign']==1. and t['h']==1e-5]
        print(row['point'],row['maximum_residual'],test,flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
