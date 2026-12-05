"""Global P0 flow/multiplier complementarity reference, not a new material law.

Boundary unknowns remain eliminated. Temporary multipliers may be negative;
only an original exact-return root with original physical gates is accepted.
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.optimize import nnls
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction,SRMState,SRMFrame,SRMTrial,_positive
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError
from elasticbem.constitutive_mc import vector,tensor


def equations(problem,parent):
    if problem.d!=2 or problem.state!='plane_strain' or problem.kp!=4 or len(problem.regions)!=1:
        raise ValueError('Initial complementarity reference requires one 2D plane-strain P0 region.')
    if problem.method!='reduced_lu' or problem.model.get('solver',{}).get('backend','dense')!='dense' or any(s.get('degree',0)!=0 for r in problem.model['regions'] for s in r['plastic_support']):
        raise ValueError('Initial complementarity reference requires Dense reduced LU and P0 supports.')
    old=problem.plastic_vector(parent.plastic_states);np_=problem.np;m=problem.m
    constants=[]
    for (_,_,par),state in zip(problem.bindings,parent.plastic_states):
        if par.psi_deg!=0:raise ValueError('Initial complementarity reference requires psi=0.')
        C=np.column_stack([vector(par.elastic.stress(tensor(np.eye(6)[j]))) for j in problem.eindices])
        mu=par.E/(2*(1+par.nu));lam=par.E*par.nu/((1+par.nu)*(1-2*par.nu))
        constants.append((par,state,C,np.eye(3)*2*mu+np.ones((3,3))*lam))
    def evaluate(w,jacobian=False):
        q=w[:np_];multipliers=w[np_:].reshape(m,6);epsilon=problem.epsilon_elastic+problem.S@q
        residual=np.zeros(len(w));J=np.zeros((len(w),len(w))) if jacobian else None
        if jacobian:J[:np_,:np_]=np.eye(np_)
        for i,(par,state,C,Cp) in enumerate(constants):
            strain=np.zeros(6);strain[problem.eindices]=epsilon[3*i:3*(i+1)]
            stress=par.elastic.stress(tensor(strain)-state.plastic_strain)
            if np.max(abs(stress[[0,1],2]))>1e-12*par.E:raise ValueError('Out-of-plane shear is unsupported.')
            a,b,t=stress[0,0],stress[1,1],stress[0,1];radius=np.hypot((a-b)/2,t)
            if radius<1e-12*par.E:raise ValueError('Degenerate in-plane trial spectrum requires a separate directional treatment.')
            angle=.5*np.arctan2(2*t,a-b);c,s=np.cos(angle),np.sin(angle)
            V=np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
            principal=np.array([(a+b)/2+radius,(a+b)/2-radius,stress[2,2]])
            flow=par.flow_normals;yield_normals=par.yield_normals;lam_i=multipliers[i]
            plastic_principal=flow.T@lam_i
            G=np.column_stack([vector(par.elastic.stress(V@np.diag(n)@V.T))[problem.pindices]/par.E for n in flow])
            rows=slice(4*i,4*(i+1));cols=slice(np_+6*i,np_+6*(i+1))
            residual[rows]=q[rows]-old[rows]-G@lam_i
            returned=principal-Cp@plastic_principal
            slack=(par.intercept-yield_normals@returned)/par.E
            rho=np.hypot(lam_i,slack);residual[cols]=rho-lam_i-slack
            if not jacobian:continue
            xx,yy,zz,xy=(C[j] for j in (0,1,2,3))
            dangle=((a-b)*xy-t*(xx-yy))/(4*radius*radius)
            dradius=(((a-b)/2)*(xx-yy)/2+t*xy)/radius
            dprincipal=np.stack([(xx+yy)/2+dradius,(xx+yy)/2-dradius,zz])
            delta=plastic_principal[0]-plastic_principal[1]
            dep=delta*np.array([[-np.sin(2*angle),np.cos(2*angle),0.],[np.cos(2*angle),np.sin(2*angle),0.],[0.,0.,0.]])
            dp=vector(par.elastic.stress(dep))[problem.pindices]/par.E
            S=problem.S[3*i:3*(i+1)]
            J[rows,:np_]-=np.outer(dp,dangle)@S;J[rows,cols]=-G
            coefficient_a=np.full(6,1/np.sqrt(2)-1);coefficient_b=coefficient_a.copy();valid=rho>0
            coefficient_a[valid]=lam_i[valid]/rho[valid]-1;coefficient_b[valid]=slack[valid]/rho[valid]-1
            J[cols,:np_]=coefficient_b[:,None]*(-yield_normals@dprincipal/par.E)@S
            J[cols,cols]=np.diag(coefficient_a)+coefficient_b[:,None]*(yield_normals@Cp@flow.T/par.E)
        return (residual,J) if jacobian else residual
    return evaluate,np.r_[old,np.zeros(6*m)]


def local_seed(problem,parent,x):
    """Represent the exact local-return flow in the unsorted principal basis."""
    q=x[:problem.np];_,local,_=problem.reduced_residual(q,1.,parent)
    epsilon=problem.epsilon_elastic+problem.S@q
    for i,((_,_,par),old,t) in enumerate(zip(problem.bindings,parent.plastic_states,local)):
        strain=np.zeros(6);strain[problem.eindices]=epsilon[3*i:3*(i+1)]
        stress=par.elastic.stress(tensor(strain)-old.plastic_strain)
        a,b,shear=stress[0,0],stress[1,1],stress[0,1]
        if np.hypot((a-b)/2,shear)<1e-12*par.E:raise ValueError('Degenerate in-plane seed spectrum unsupported.')
        angle=.5*np.arctan2(2*shear,a-b);c,s=np.cos(angle),np.sin(angle);V=np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
        delta=V.T@(t.state.plastic_strain-old.plastic_strain)@V;diagonal=np.diag(delta)
        tolerance=1e-10*max(float(np.linalg.norm(delta)),1e-8)
        if np.linalg.norm(delta-np.diag(diagonal))>tolerance:raise ValueError('Local seed is not coaxial with its trial stress.')
        returned=np.diag(V.T@t.state.stress@V);faces=par.yield_normals@returned-par.intercept
        active=np.flatnonzero(abs(faces)<=1e-10*max(1.,abs(par.intercept),float(np.linalg.norm(returned))))
        multipliers=np.zeros(6)
        if np.linalg.norm(diagonal)>tolerance:
            if not len(active):raise ValueError('Nonzero local flow has no active seed face.')
            multipliers[active],error=nnls(par.flow_normals[active].T,diagonal)
            if error>tolerance:raise ValueError('Nonnegative seed multipliers do not reconstruct the local flow.')
        x[problem.np+6*i:problem.np+6*(i+1)]=multipliers
    return x


def trial(solver,parent,F,max_evaluations=120,warm_start=False):
    if type(max_evaluations) is not int or not 1<=max_evaluations<=1000:
        raise ValueError('A bounded positive integer evaluation budget is required.')
    if type(warm_start) is not bool:raise ValueError('Warm-start flag must be boolean.')
    solver._check(parent);F=_positive(F);p=solver.problem;fixed=parent.current.coupled;before=parent.fingerprint()
    if fixed.factor!=1. or F<=parent.current.strength_factor:raise ValueError('Full gravity and increasing strength factor required.')
    with solver._strength(F):
        evaluate,x0=equations(p,fixed);history=[]
        if warm_start:x0=local_seed(p,fixed,x0)
        initial_residual=float(max(abs(evaluate(x0))))
        def fun(x):
            r=evaluate(x);history.append(float(max(abs(r))));return r
        result=least_squares(fun,x0,jac=lambda x:evaluate(x,True)[1],method='trf',tr_solver='lsmr',x_scale='jac',
            tr_options=dict(atol=1e-13,btol=1e-13,maxiter=3*len(x0)),ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=max_evaluations)
        residual=evaluate(result.x);q=result.x[:p.np];original,local,z=p.reduced_residual(q,1.,fixed)
        detail=dict(F=F,maximum_complementarity_residual=float(max(abs(residual))),maximum_original_return_residual=float(max(abs(original))),
            nfev=result.nfev,residual_history=history,source_unknowns=p.np,multiplier_unknowns=6*p.m,
            minimum_multiplier=float(min(result.x[p.np:])),temporary_negative_multipliers_allowed=True,warm_start=warm_start,
            initial_complementarity_residual=initial_residual,Fs=None,parent_preserved=parent.fingerprint()==before)
        if not np.isfinite(residual).all() or not np.isfinite(original).all() or max(abs(residual))>p.tolerance or max(abs(original))>p.tolerance:
            raise NonlinearError('COMPLEMENTARITY_ROOT_UNMET','Global complementarity trial fails original exact-return root certification.',detail)
        candidate=CoupledState(p.signature,z,tuple(t.state for t in local),fixed.factors+(1.,));checks=p.certify(candidate)
        limits=dict(boundary_residual=1e-8,constitutive_stress_residual=1e-8,local_state_residual=1e-8,relative_force_imbalance=1e-7)
        if any(not np.isfinite(checks[k]) or not 0<=checks[k]<=limit for k,limit in limits.items()):
            raise NonlinearError('COMPLEMENTARITY_PHYSICAL_UNMET','Complementarity root fails original physical gates.',dict(detail,physical=checks))
        candidate=p.commit(fixed,CoupledTrial(candidate,local,fixed.fingerprint(),dict(converged=True)))
    assert parent.fingerprint()==before
    detail.update(converged=True,physical_checks=checks,classification='ACCEPTED_EQUILIBRIUM_ONLY')
    return SRMTrial(SRMState(solver.signature,parent.frames+(SRMFrame(F,'strength',candidate),)),before,detail)


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    out=base/'complementarity_retry';out.mkdir(parents=True,exist_ok=False);write(out/'provenance.json',solver_provenance(__file__))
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
