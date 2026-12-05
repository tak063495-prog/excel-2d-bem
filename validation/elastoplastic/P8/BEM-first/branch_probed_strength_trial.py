"""Experimental branch-aware directions with unchanged exact-return gates."""
import numpy as np
from relocate_case3 import HERE,read,write,solver_provenance,digest
from elasticbem.strength_reduction import StrengthReduction,SRMState,SRMFrame,SRMTrial,_positive
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError


def trial(solver,parent,F,max_cuts=48,probe_branches=False):
    if type(max_cuts) is not int or not 1<=max_cuts<=64 or type(probe_branches) is not bool:
        raise ValueError('Bounded integer cuts and boolean branch flag required.')
    solver._check(parent);F=_positive(F);p=solver.problem;fixed=parent.current.coupled;before=parent.fingerprint()
    if p.d!=2 or p.state!='plane_strain' or p.method!='reduced_lu' or p.model.get('solver',{}).get('backend','dense')!='dense':
        raise ValueError('Initial branch prototype requires dense 2D plane-strain reduced LU.')
    if any(s.get('degree',0)!=0 for r in p.model['regions'] for s in r['plastic_support']) or any(par.psi_deg!=0 for _,_,par in p.bindings):
        raise ValueError('Initial branch prototype requires P0 and psi=0.')
    if fixed.factor!=1. or F<=parent.current.strength_factor:raise ValueError('Full gravity and increasing strength factor required.')
    history=[];accepted=[];calls=0
    with solver._strength(F):
        q=p.plastic_vector(fixed.plastic_states)
        def evaluate(value,jacobian=False):
            nonlocal calls
            calls+=1;return p.reduced_residual(value,1.,fixed,1e-13,jacobian)
        def search(direction,residual):
            if not np.isfinite(direction).all():return None
            for cut in range(max_cuts):
                candidate=q+2.**(-cut)*direction
                try:r,_,_=evaluate(candidate)
                except (ValueError,RuntimeError):continue
                if np.isfinite(r).all() and np.linalg.norm(r)<(1-1e-4*2.**(-cut))*np.linalg.norm(residual):
                    return dict(q=candidate,cut=cut,norm=float(np.linalg.norm(r)))
            return None
        for iteration in range(p.maxiter+1):
            r,local,z,J=evaluate(q,True);maximum=float(max(abs(r)));history.append(maximum)
            if np.isfinite(r).all() and maximum<=p.tolerance:break
            if iteration==p.maxiter:raise NonlinearError('BRANCH_PROBE_LIMIT','Original root remains unresolved.',dict(residual_history=history,accepted_directions=accepted,parent_preserved=True))
            direction=np.linalg.solve(J,-r);best=search(direction,r);kind='newton'
            if probe_branches and (best is None or best['cut']>8):
                for sign in (1.,-1.):
                    for size in (1e-2,1e-3,1e-4):
                        try:
                            *_,probe=evaluate(q+sign*size*direction,True)
                            alternative=np.linalg.solve(probe,-r);candidate=search(alternative,r)
                        except (ValueError,RuntimeError,np.linalg.LinAlgError):continue
                        if candidate is not None and (best is None or candidate['norm']<best['norm']):
                            best=candidate;kind=f'branch_{sign:g}_{size:g}'
            if best is None:raise NonlinearError('BRANCH_PROBE_LINE_SEARCH','No exact-residual descent found.',dict(residual_history=history,accepted_directions=accepted,parent_preserved=True))
            q=best['q'];accepted.append(dict(kind=kind,cut=best['cut'],residual_norm=best['norm']))
        r,local,z=evaluate(q);maximum=float(max(abs(r)))
        if not np.isfinite(r).all() or maximum>p.tolerance:raise NonlinearError('BRANCH_PROBE_ROOT_UNMET','Original exact-return root unmet.',dict(maximum_residual=maximum,parent_preserved=True))
        state=CoupledState(p.signature,z,tuple(t.state for t in local),fixed.factors+(1.,));checks=p.certify(state)
        limits=dict(boundary_residual=1e-8,constitutive_stress_residual=1e-8,local_state_residual=1e-8,relative_force_imbalance=1e-7)
        if any(not np.isfinite(checks[k]) or not 0<=checks[k]<=limit for k,limit in limits.items()):
            raise NonlinearError('BRANCH_PROBE_PHYSICAL_UNMET','Fresh original strict checks unmet.',dict(physical=checks,parent_preserved=True))
        state=p.commit(fixed,CoupledTrial(state,local,fixed.fingerprint(),dict(converged=True)))
    assert parent.fingerprint()==before
    detail=dict(converged=True,F=F,maximum_original_return_residual=maximum,residual_history=history,
        accepted_directions=accepted,residual_evaluations=calls,max_cuts=max_cuts,branch_probes=probe_branches,
        physical_checks=checks,parent_preserved=True,classification='ACCEPTED_EQUILIBRIUM_ONLY',Fs=None)
    return SRMTrial(SRMState(solver.signature,parent.frames+(SRMFrame(F,'strength',state),)),before,detail)


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';raw=read(base/'accepted.json');out=base/'branch_probed_retry';out.mkdir(parents=True,exist_ok=False)
    write(out/'provenance.json',dict(**solver_provenance(__file__),input_hash=digest(base/'input.json'),parent_hash=digest(base/'accepted.json')))
    solver=StrengthReduction(read(base/'input.json'),raw['frames'][0]['strength_factor']);parent=solver.restore(raw);rows=[]
    for probes in (False,True):
        before=parent.fingerprint();name='branch_probes' if probes else 'long_cuts'
        try:
            attempt=trial(solver,parent,parent.current.strength_factor+.001,48,probes);candidate=solver.commit(parent,attempt)
            write(out/f'{name}_accepted.json',candidate.to_dict());row=dict(name=name,status='ACCEPTED_EQUILIBRIUM_ONLY',detail=attempt.report)
        except Exception as exc:row=dict(name=name,status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}))
        assert parent.fingerprint()==before;rows.append(row);write(out/'report.json',dict(status='DIAGNOSTIC_ONLY',rows=rows,Fs=None,parent_preserved=True))
        print(name,row['status'],row.get('code'),flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
