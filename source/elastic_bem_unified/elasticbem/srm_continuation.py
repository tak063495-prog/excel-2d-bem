"""Displacement-parameterized equilibrium trials for fixed-partition SRM.

Strength F is an additional unknown, with fixed gravity=1. Accepted frames
still retain the actual strength/load path for replay. A decreasing-F root is
reported as a turning candidate without committing it or declaring collapse.
"""
import numpy as np
from .elastoplastic import CoupledState,CoupledTrial,NonlinearError
from .strength_reduction import SRMFrame,SRMState,SRMTrial,_positive
from .constitutive_mc import ConstitutiveError


def boundary_control(problem,region_name,point,component):
    if problem.d!=2 or not isinstance(component,int) or isinstance(component,bool) or not 0<=component<2:
        raise ValueError('A 2D displacement component 0/1 is required.')
    names=[r['name'] for r in problem.regions]
    if region_name not in names:raise ValueError('Unknown displacement control region.')
    k=names.index(region_name);mesh=problem.regions[k]['mesh'];point=np.asarray(point,float)
    if point.shape!=(2,) or not np.isfinite(point).all():raise ValueError('Finite boundary control point required.')
    candidates=[(distance,e,st) for e in range(mesh.ne) for st,distance in [mesh.closest(e,point)]]
    distance,e,st=min(candidates,key=lambda v:v[0])
    if distance>1e-10*mesh.scale or not mesh.planar[e] or abs(float(st[0]))>=1-1e-8:
        raise ValueError('Control point must be strictly inside a straight boundary element.')
    unknown={(a,i,j):c+j for kind,nodes,c,scale in problem.groups if kind=='external' for a,i in nodes for j in range(2) if not problem.regions[a]['mask'][i,j]}
    row=np.zeros(problem.n);N=mesh.shape(st[None])[0]
    for local,value in enumerate(N):
        key=(k,mesh.nfield*e+local,component)
        if key not in unknown:raise ValueError('Control component must be an external unknown displacement.')
        row[unknown[key]]+=value
    return row,dict(region=region_name,point=point.tolist(),component=component,element=int(e),natural_coordinate=st.tolist())


def displacement_trial(solver,parent,region_name,point,component,target,*,strength_guess=None,maxiter=60,strength_difference_step=1e-5):
    """Vary the strength derivative for diagnostics without changing root gates."""
    solver._check(parent);p=solver.problem
    if parent.current.coupled.factor!=1.:raise ValueError('Complete gravity ramp before displacement-parameterized SRM.')
    if not np.isscalar(target) or isinstance(target,(bool,np.bool_)) or not np.isfinite(target):raise ValueError('Finite control displacement required.')
    if not isinstance(maxiter,int) or isinstance(maxiter,bool) or maxiter<1:raise ValueError('Positive continuation iteration limit required.')
    try:
        valid_step=not isinstance(strength_difference_step,(bool,np.bool_)) and isinstance(strength_difference_step,(int,float,np.integer,np.floating)) and np.isfinite(float(strength_difference_step)) and strength_difference_step>0
    except (TypeError,ValueError,OverflowError):valid_step=False
    if not valid_step:
        raise ValueError('Positive finite strength derivative step required.')
    row,control=boundary_control(p,region_name,point,component);target=float(target)
    current=p.length*float(row@parent.current.coupled.boundary_unknown)
    if abs(target-current)<=1e-14*max(1.,abs(current)):raise ValueError('Continuation requires a changed control displacement.')
    control.update(target=target,previous=current)
    guess=_positive(parent.current.strength_factor+.001 if strength_guess is None else strength_guess)
    before=parent.fingerprint();fixed_parent=parent.current.coupled;w=np.r_[p.plastic_vector(fixed_parent.plastic_states),guess];history=[]
    def evaluate(w,jacobian=False):
        F=_positive(w[-1]);q=w[:-1]
        with solver._strength(F):packet=p.reduced_residual(q,1.,fixed_parent,1e-13,jacobian)
        r,tr,z=packet[:3];res=np.r_[r,row@z-target/p.length]
        if not jacobian:return res,tr,z
        h=min(strength_difference_step*max(1.,F),.25*F)
        if F+h==F or F-h==F:raise ValueError('Strength derivative step is below floating-point resolution.')
        with solver._strength(F+h):plus=p.reduced_residual(q,1.,fixed_parent)[0]
        with solver._strength(F-h):minus=p.reduced_residual(q,1.,fixed_parent)[0]
        J=np.empty((p.np+1,p.np+1));J[:-1,:-1]=packet[3];J[:-1,-1]=(plus-minus)/(2*h)
        J[-1,:-1]=row@p.Zp;J[-1,-1]=0.
        return res,tr,z,J
    if p.method!='reduced_lu':raise ValueError('Displacement continuation currently requires reduced_lu.')
    for iteration in range(maxiter+1):
        try:r,tr,z,J=evaluate(w,True)
        except ConstitutiveError as exc:raise NonlinearError(exc.code,str(exc),dict(parent_preserved=parent.fingerprint()==before)) from exc
        norm=float(max(abs(r)));history.append(norm)
        if norm<=p.tolerance:break
        if iteration==maxiter:raise NonlinearError('BRANCH_NONLINEAR_LIMIT','Displacement continuation is unresolved; no Fs conclusion.',dict(residual_history=history,control=control))
        try:delta=np.linalg.solve(J,-r)
        except np.linalg.LinAlgError as exc:raise NonlinearError('BRANCH_SINGULAR_JACOBIAN','Control has insufficient strength sensitivity or tangent is singular; no Fs conclusion.',dict(residual_history=history,control=control)) from exc
        for cut in range(24):
            candidate=w+delta*2.**(-cut)
            try:rr,_,_=evaluate(candidate)
            except (ValueError,ConstitutiveError,NonlinearError):continue
            if np.linalg.norm(rr)<(1-1e-4*2.**(-cut))*np.linalg.norm(r):w=candidate;break
        else:raise NonlinearError('BRANCH_LINE_SEARCH_UNRESOLVED','Displacement continuation is unresolved; no Fs conclusion.',dict(residual_history=history,control=control))
    F=float(w[-1]);candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),fixed_parent.factors+(1.,))
    with solver._strength(F):
        checks=p.certify(candidate)
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('BRANCH_PHYSICAL_RESIDUAL_UNMET','Independent displacement continuation checks fail; no Fs conclusion.',checks)
        fixed=CoupledTrial(candidate,tr,fixed_parent.fingerprint(),dict(converged=True))
        candidate=p.commit(fixed_parent,fixed)
    if parent.fingerprint()!=before:raise RuntimeError('Displacement continuation changed its accepted parent.')
    report=dict(converged=True,kind='strength_displacement_control',strength_factor=F,gravity_load_factor=1.,control=control,
                iterations=iteration,residual_history=history,physical_checks=checks,parent_preserved=True,
                classification='ACCEPTED_EQUILIBRIUM_BRANCH; stability and Fs not established',strength_derivative='centered finite difference; fixed parent; unchanged C and source maps',
                strength_difference_step=float(strength_difference_step))
    if F<=parent.current.strength_factor:
        raise NonlinearError('STRENGTH_TURNING_CANDIDATE','A certified root has nonincreasing F; accepted prefix retained; turning candidate is not a collapse or Fs conclusion.',dict(report,converged=False,classification='CERTIFIED_TURNING_CANDIDATE; not committed; Fs not established',candidate=candidate.to_dict()))
    state=SRMState(solver.signature,parent.frames+(SRMFrame(F,'strength',candidate),))
    return SRMTrial(state,before,report)
