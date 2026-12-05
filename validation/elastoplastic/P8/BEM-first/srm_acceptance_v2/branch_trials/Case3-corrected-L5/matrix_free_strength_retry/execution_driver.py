"""Jacobian-free fixed-strength diagnostic with the original acceptance gates."""
import numpy as np
from scipy.optimize import newton_krylov,NoConvergence
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction,SRMState,SRMFrame,SRMTrial,_positive
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError


def trial(solver,parent,F,maxiter=80,rdiff=1e-7):
    solver._check(parent);F=_positive(F);p=solver.problem;fixed=parent.current.coupled
    if fixed.factor!=1. or F<=parent.current.strength_factor:raise ValueError('Full gravity and increasing strength factor required.')
    if type(maxiter) is not int or maxiter<1 or not np.isfinite(rdiff) or rdiff<=0:raise ValueError('Positive iteration and difference controls required.')
    before=parent.fingerprint();q0=p.plastic_vector(fixed.plastic_states);history=[];converged=True
    with solver._strength(F):
        def fun(q):
            r,_,_=p.reduced_residual(q,1.,fixed);history.append(float(max(abs(r))));return r
        try:root=newton_krylov(fun,q0,method='lgmres',rdiff=rdiff,inner_maxiter=100,outer_k=10,maxiter=maxiter,f_tol=p.tolerance,line_search='armijo')
        except NoConvergence as exc:root=np.asarray(exc.args[0]);converged=False
        residual,local,z=p.reduced_residual(root,1.,fixed);maximum=float(max(abs(residual)))
        detail=dict(F=F,maximum_residual=maximum,function_evaluations=len(history),residual_history=history,optimizer_converged=converged,
            normalized_last_eigenstress=np.asarray(root).tolist(),parent_preserved=parent.fingerprint()==before,Fs=None,rdiff=rdiff)
        if not np.isfinite(residual).all() or maximum>p.tolerance:
            raise NonlinearError('MATRIX_FREE_ROOT_UNMET','Matrix-free trial did not reach the original root tolerance.',detail)
        candidate=CoupledState(p.signature,z,tuple(t.state for t in local),fixed.factors+(1.,));checks=p.certify(candidate)
        limits=dict(boundary_residual=1e-8,constitutive_stress_residual=1e-8,local_state_residual=1e-8,relative_force_imbalance=1e-7)
        if any(not np.isfinite(checks[k]) or not 0<=checks[k]<=limit for k,limit in limits.items()):
            raise NonlinearError('MATRIX_FREE_PHYSICAL_UNMET','Matrix-free root fails original strict physics.',dict(detail,physical=checks,uncommitted_candidate=candidate.to_dict()))
        candidate=p.commit(fixed,CoupledTrial(candidate,local,fixed.fingerprint(),dict(converged=True)))
    assert parent.fingerprint()==before
    detail.update(converged=True,physical_checks=checks,classification='ACCEPTED_EQUILIBRIUM_ONLY')
    return SRMTrial(SRMState(solver.signature,parent.frames+(SRMFrame(F,'strength',candidate),)),before,detail)


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    out=base/'matrix_free_strength_retry';out.mkdir(parents=True,exist_ok=False);write(out/'provenance.json',solver_provenance(__file__))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw);before=parent.fingerprint();target=parent.current.strength_factor+.001
    try:
        attempt=trial(solver,parent,target);candidate=solver.commit(parent,attempt)
        write(out/'candidate.json',candidate.to_dict());report=dict(status='ACCEPTED_EQUILIBRIUM_ONLY',F=target,detail=attempt.report,Fs=None)
    except Exception as exc:report=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),Fs=None)
    assert parent.fingerprint()==before;report['parent_preserved']=True;write(out/'report.json',report)
    print(report['status'],report.get('code'),flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
