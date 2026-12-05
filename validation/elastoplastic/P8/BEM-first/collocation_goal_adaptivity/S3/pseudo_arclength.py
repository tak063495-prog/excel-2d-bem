"""Experimental pseudo-arclength for fixed-partition, reduced Exact MC SRM."""
import numpy as np

from elasticbem.constitutive_mc import ConstitutiveError
from elasticbem.elastoplastic import CoupledState, CoupledTrial, NonlinearError
from elasticbem.strength_reduction import SRMFrame, SRMState, SRMTrial, _positive


def correct(evaluate, previous, current, step, tolerance, max_iterations, residual_scale=1.):
    """Solve G(y)=0 and the secant-normal predictor hyperplane in scaled coordinates."""
    secant = current-previous
    norm = np.linalg.norm(secant)
    if not np.isfinite(norm) or norm<=1e-14:
        raise ValueError("Two distinct accepted states are required")
    direction = secant/norm
    predictor = current+step*direction
    y = predictor.copy()
    history = []

    def augmented(candidate, jacobian):
        values = evaluate(candidate,jacobian)
        if jacobian:
            residual, tangent = values
        else:
            residual = values
        constraint = float(direction@(candidate-predictor))
        if not np.isfinite(residual).all() or not np.isfinite(constraint):
            raise ValueError("Nonfinite continuation residual")
        vector = np.r_[residual/residual_scale,constraint]
        if jacobian:
            matrix = np.vstack((tangent/residual_scale,direction))
            if not np.isfinite(matrix).all():
                raise ValueError("Nonfinite continuation tangent")
            return vector,matrix
        return vector

    for iteration in range(max_iterations+1):
        try:
            residual,matrix = augmented(y,True)
        except (ValueError, ConstitutiveError, NonlinearError) as error:
            raise NonlinearError("ARC_EVALUATION_UNMET",str(error),dict(residual_history=history)) from error
        history.append(dict(equilibrium=float(np.max(abs(residual[:-1]))*residual_scale),
                            arc=abs(float(residual[-1]))))
        if history[-1]["equilibrium"]<=tolerance and history[-1]["arc"]<=tolerance/residual_scale:
            return y,dict(iterations=iteration,residual_history=history,tangent=direction)
        if iteration==max_iterations:
            break
        try:
            correction=np.linalg.solve(matrix,-residual)
        except np.linalg.LinAlgError as error:
            raise NonlinearError("ARC_SINGULAR_BORDER","Singular augmented tangent",
                                 dict(residual_history=history)) from error
        for cut in range(24):
            candidate=y+correction*2.**(-cut)
            try:
                value=augmented(candidate,False)
            except (ValueError, ConstitutiveError, NonlinearError):
                continue
            if np.linalg.norm(value)<(1-1e-4*2.**(-cut))*np.linalg.norm(residual):
                y=candidate
                break
        else:
            raise NonlinearError("ARC_LINE_SEARCH_UNRESOLVED","No residual-decreasing arc trial",
                                 dict(residual_history=history))
    raise NonlinearError("ARC_ITERATION_LIMIT","Pseudo-arclength iteration limit",
                         dict(residual_history=history))


def arc_trial(solver, parent, step, *, max_iterations=30):
    solver._check(parent)
    step = _positive(step)
    if type(max_iterations) is not int or max_iterations<1:
        raise ValueError("A positive integer iteration budget is required")
    p = solver.problem
    if (p.method!="reduced_lu" or len(parent.frames)<2
            or any(f.coupled.factor!=1. for f in parent.frames[-2:])):
        raise ValueError("Two accepted full-gravity states and a fixed reduced LU are required")
    before = parent.fingerprint()
    frame, fixed = parent.current,parent.current.coupled
    last = parent.frames[-2]
    q_scale = .01*np.sqrt(p.np)
    scale = np.r_[np.full(p.np,q_scale),1.]
    previous = np.r_[p.plastic_vector(last.coupled.plastic_states),last.strength_factor]/scale
    current = np.r_[p.plastic_vector(fixed.plastic_states),frame.strength_factor]/scale

    def packet(q,F,jacobian=False):
        with solver._strength(_positive(F)):
            return p.reduced_residual(q,1.,fixed,1e-13,jacobian)

    def evaluate(y,jacobian):
        q,F = (y*scale)[:-1],float(y[-1])
        result = packet(q,F,jacobian)
        if not jacobian:
            return result[0]
        h=min(1e-5*max(1.,F),.25*F)
        column=(packet(q,F+h)[0]-packet(q,F-h)[0])/(2*h)
        return result[0],np.column_stack((result[3],column))*scale

    y,detail=correct(evaluate,previous,current,step,p.tolerance,max_iterations,q_scale)
    q,F=(y*scale)[:-1],float(y[-1])
    root, local, z=packet(q,F)
    if not np.isfinite(root).all() or np.max(abs(root))>p.tolerance:
        raise NonlinearError("ARC_ROOT_UNMET","Fresh Exact MC return failed",detail)
    candidate=CoupledState(p.signature,z,tuple(t.state for t in local),fixed.factors+(1.,))
    with solver._strength(F):
        checks=p.certify(candidate)
        bounds=dict(boundary_residual=1e-8,constitutive_stress_residual=1e-8,
                    local_state_residual=1e-8,relative_force_imbalance=1e-7)
        if any(not np.isfinite(checks[key]) or not 0<=checks[key]<=limit for key,limit in bounds.items()):
            raise NonlinearError("ARC_PHYSICAL_RESIDUAL_UNMET","Independent physical checks failed",checks)
        candidate=p.commit(fixed,CoupledTrial(candidate,local,fixed.fingerprint(),dict(converged=True)))
    assert parent.fingerprint()==before
    direction=detail.pop("tangent")
    detail.update(converged=True,Fs=None,F=F,from_F=frame.strength_factor,step=step,
                  previous_secant_dF_ds=float(direction[-1]),q_scale=float(q_scale),
                  physical_checks=checks,parent_preserved=True,classification="DISCRETE_EQUILIBRIUM_ONLY")
    if F<=frame.strength_factor:
        detail.update(converged=False,classification="CERTIFIED_TURNING_CANDIDATE",
                      candidate=candidate.to_dict())
        raise NonlinearError("ARC_TURNING_CANDIDATE","Nonincreasing F; accepted prefix retained",detail)
    trial_state=SRMState(solver.signature,parent.frames+(SRMFrame(F,"strength",candidate),))
    return SRMTrial(trial_state,before,detail)
