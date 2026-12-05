"""Validation-only fixed-active-set SRM parameter derivative, psi=0.

This is an experimental controller for the independent global FEM reference.
The exact MC stress update and every root/force gate are unchanged.
"""
import numpy as np
from scipy.sparse import bmat,csr_matrix
from scipy.sparse.linalg import spsolve
from elasticbem.constitutive_mc import MCParameters,PAIRS
from slope_fem import SlopeFEM,TurningCandidate


def stress_strength_derivative(base,F,parent,trial):
    """d sigma/dF at fixed total strain and fixed accepted plastic history.

    For SRM, sin(phi_F)=tan(phi0)/sqrt(F^2+tan(phi0)^2) and
    k_F=2*c0/sqrt(F^2+tan(phi0)^2). With fixed psi=0, flow G is
    independent of F. Differentiate active yield equalities:
    (f C G^T) lambda' = f' sigma - k', sigma'=-C G^T lambda'.
    Principal trial directions are independent of F at fixed strain/history.
    """
    if not np.isfinite(F) or F<=0 or base.psi_deg!=0:raise ValueError('Positive SRM factor and fixed psi=0 required.')
    if trial.parent_fingerprint!=parent.fingerprint() or not trial.report['converged']:
        raise ValueError('Derivative requires a converged trial of this fixed parent.')
    if trial.report['state']=='plane_stress':raise ValueError('Experimental derivative does not condense plane stress.')
    branch=trial.report['branch']
    if branch in ['elastic','hydrostatic_line','apex']:return np.zeros((3,3))
    parameters=MCParameters(base.E,base.nu,base.c/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(base.phi_deg))/F))),0.)
    active=[PAIRS.index(pair) for pair in trial.active_faces]
    f=parameters.yield_normals[active];g=parameters.flow_normals[active];C=parameters.principal_C
    principal=np.asarray(trial.report['principal_stress']);tan0=np.tan(np.deg2rad(base.phi_deg));den=(F*F+tan0*tan0)**1.5
    rhs=np.array([F/den*(2*base.c-tan0*(principal[i]+principal[j])) for i,j in trial.active_faces])
    derivative=-C@g.T@np.linalg.solve(f@C@g.T,rhs)
    elastic_trial=parameters.elastic.stress(trial.state.strain-parent.plastic_strain)
    _,rotation=np.linalg.eigh(elastic_trial);rotation=rotation[:,::-1]
    result=rotation@np.diag(derivative)@rotation.T
    if not np.isfinite(result).all():raise ValueError('Nonfinite strength derivative.')
    return (result+result.T)/2


class AnalyticStrengthFEM(SlopeFEM):
    def strength_derivative(self,F,parent,trials):
        p=self.material;base=MCParameters(p['E'],p['nu'],p['c'],p['phi_deg'],0.)
        derivative=np.array([stress_strength_derivative(base,F,old,t)[[0,1,0],[0,1,1]] for old,t in zip(parent.points,trials)]).reshape(-1,3,3)
        local=np.einsum('egij,egi,eg->ej',self.B,derivative,self.weights)
        return np.bincount(self.dofs.ravel(),weights=local.ravel(),minlength=self.n)

    def displacement_trial(self,parent,row,target,maxiter=60):
        if not parent.frames or parent.frames[-1][1]!=1.:raise ValueError('Complete reference gravity path first.')
        before=parent.fingerprint();u=parent.u.copy();F=float(parent.frames[-1][0])+.001;history=[]
        def evaluate(u,F,jac=False):
            packet=self.evaluate(u,F,1.,parent,jac);r,tr=packet[:2];res=np.r_[r[self.free]/self.scale,(row@u-target)/20.]
            if not jac:return res,r,tr
            dF=self.strength_derivative(F,parent,tr)
            J=bmat([[packet[2][self.free][:,self.free]/self.scale,csr_matrix(dF[self.free,None]/self.scale)],
                    [csr_matrix(row[None,self.free]/20.),csr_matrix((1,1))]],format='csr')
            return res,r,tr,J
        for iteration in range(maxiter+1):
            res,r,tr,J=evaluate(u,F,True);norm=float(max(abs(res)));history.append(norm)
            if norm<=1e-12:break
            if iteration==maxiter:raise RuntimeError('FEM_ANALYTIC_BRANCH_NEWTON_UNDETERMINED')
            delta=spsolve(J,-res)
            if not np.isfinite(delta).all():raise RuntimeError('FEM_ANALYTIC_BRANCH_SINGULAR_UNDETERMINED')
            for cut in range(24):
                step=2.**(-cut);v=u.copy();v[self.free]+=delta[:-1]*step;newF=F+delta[-1]*step
                try:rr,_,_=evaluate(v,newF)
                except (ValueError,RuntimeError):continue
                if np.linalg.norm(rr)<(1-1e-4*step)*np.linalg.norm(res):u=v;F=float(newF);break
            else:raise RuntimeError('FEM_ANALYTIC_BRANCH_LINE_SEARCH_UNDETERMINED')
        candidate,report=self._accept(u,F,1.,parent,tr,r,history);report.update(control_displacement=float(row@u),control_target=float(target),controller='EXPERIMENTAL_FIXED_ACTIVE_SET_STRENGTH_DERIVATIVE')
        if parent.fingerprint()!=before:raise RuntimeError('Independent FEM branch changed parent.')
        if F<=parent.frames[-1][0]:raise TurningCandidate(candidate,report)
        return candidate,report
