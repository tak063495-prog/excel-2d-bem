"""Research trust-region continuation; original residual and physical gates."""
import numpy as np
from scipy.optimize import least_squares
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction,SRMState,SRMFrame,SRMTrial
from elasticbem.srm_continuation import boundary_control
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError


def trial(solver,parent,region,point,component,target,max_evaluations=120):
    solver._check(parent);p=solver.problem
    if p.method!='reduced_lu' or parent.current.coupled.factor!=1.:raise ValueError('Requires reduced LU and full gravity.')
    row,control=boundary_control(p,region,point,component);before=parent.fingerprint();fixed=parent.current.coupled
    if isinstance(target,(bool,np.bool_)) or not np.isscalar(target) or not np.isfinite(target):raise ValueError('Finite target required.')
    if type(max_evaluations) is not int or max_evaluations<1:raise ValueError('Positive integer evaluation budget required.')
    initial=np.r_[p.plastic_vector(fixed.plastic_states),parent.current.strength_factor+.001];history=[]
    def evaluate(w,jac=False):
        F=w[-1];q=w[:-1]
        with solver._strength(F):packet=p.reduced_residual(q,1.,fixed,1e-13,jac)
        res=np.r_[packet[0],row@packet[2]-target/p.length]
        if not jac:return res,packet[1],packet[2]
        h=min(1e-7*max(1.,F),.25*F)
        with solver._strength(F+h):plus=p.reduced_residual(q,1.,fixed)[0]
        with solver._strength(F-h):minus=p.reduced_residual(q,1.,fixed)[0]
        J=np.zeros((p.np+1,p.np+1));J[:-1,:-1]=packet[3];J[:-1,-1]=(plus-minus)/(2*h);J[-1,:-1]=row@p.Zp
        return J
    def fun(w):
        r,_,_=evaluate(w);history.append(float(max(abs(r))));return r
    lower=np.full(len(initial),-np.inf);lower[-1]=np.finfo(float).tiny
    result=least_squares(fun,initial,jac=lambda w:evaluate(w,True),method='trf',tr_solver='exact',
        x_scale='jac',bounds=(lower,np.full(len(initial),np.inf)),ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=max_evaluations)
    residual,local,z=evaluate(result.x);maximum=float(max(abs(residual)))
    detail=dict(maximum_residual=maximum,residual_history=history,nfev=result.nfev,optimizer_status=int(result.status),
        strength_difference_step=1e-7,parent_preserved=parent.fingerprint()==before,Fs=None,
        classification='UNCOMMITTED_NUMERICAL_TRIAL',last_strength=float(result.x[-1]))
    if not np.isfinite(residual).all() or maximum>p.tolerance:raise NonlinearError('TRUST_REGION_ROOT_UNMET','Trust-region least-squares minimum is not an accepted root.',detail)
    candidate=CoupledState(p.signature,z,tuple(t.state for t in local),fixed.factors+(1.,));F=float(result.x[-1])
    with solver._strength(F):checks=p.certify(candidate)
    limits=dict(boundary_residual=1e-8,constitutive_stress_residual=1e-8,local_state_residual=1e-8,relative_force_imbalance=1e-7)
    if any(not np.isfinite(checks[k]) or not 0<=checks[k]<=limit for k,limit in limits.items()):
        raise NonlinearError('TRUST_REGION_PHYSICAL_UNMET','Candidate fails original strict physical gates.',dict(detail,physical=checks))
    with solver._strength(F):candidate=p.commit(fixed,CoupledTrial(candidate,local,fixed.fingerprint(),dict(converged=True)))
    assert parent.fingerprint()==before
    detail.update(converged=True,physical_checks=checks,control=dict(control,target=target),classification='ACCEPTED_EQUILIBRIUM_ONLY')
    if F<=parent.current.strength_factor:raise NonlinearError('STRENGTH_TURNING_CANDIDATE','Certified nonincreasing F is not an Fs conclusion.',dict(detail,candidate=candidate.to_dict()))
    state=SRMState(solver.signature,parent.frames+(SRMFrame(F,'strength',candidate),))
    return SRMTrial(state,before,detail)


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    control=read(base/'report.json')['failure']['detail']['control'];out=base/'trust_region_retry';out.mkdir(parents=True,exist_ok=False)
    write(out/'provenance.json',solver_provenance(__file__));solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw)
    before=parent.fingerprint()
    try:
        attempt=trial(solver,parent,control['region'],control['point'],control['component'],control['target'])
        candidate=solver.commit(parent,attempt);write(out/'candidate.json',candidate.to_dict())
        report=dict(status='ACCEPTED_EQUILIBRIUM_ONLY',F=candidate.current.strength_factor,detail=attempt.report,Fs=None)
    except Exception as exc:report=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),Fs=None)
    assert parent.fingerprint()==before;report['parent_preserved']=True;write(out/'report.json',report)
    print(report['status'],report.get('F'),report.get('code'),flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
