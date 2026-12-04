"""Overdetermined exact-MC equations with polynomial coefficients as unknowns."""
import time
import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import lstsq
from oversampled_trial import OversampledProblem
from elasticbem.polynomial_state import PolynomialPatch
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError


class CoefficientProblem(OversampledProblem):
    def __init__(self,model,ratio):
        super().__init__(model,ratio)
        count=sum(4*len(patch.exponents) for _,patch,_ in self.polynomial_groups)
        self.evaluation=np.zeros((self.np,count));cursor=0
        for _,patch,ids in self.polynomial_groups:
            base=PolynomialPatch(patch.cell,patch.degree);n=len(base.points)
            scalar=[]
            for j in range(n):
                values=np.zeros((n,3,3));values[j,0,0]=1.
                scalar.append(base.polynomial(values).evaluate(patch.points)[:,0,0])
            E=np.kron(np.array(scalar).T,np.eye(4))
            self.evaluation[ids[0]*4:(ids[-1]+1)*4,cursor:cursor+4*n]=E;cursor+=4*n
        self.coefficient_strain=self.S@self.evaluation
        self.coefficient_boundary=self.Zp@self.evaluation

    def trial(self,factor,parent):
        self._check_parent(parent)
        if not np.isfinite(factor) or factor<0:raise ValueError('Finite nonnegative factor required.')
        before=parent.fingerprint();start=time.perf_counter();history=[]
        p0=self.plastic_vector(parent.plastic_states)
        a0=lstsq(self.evaluation,p0,lapack_driver='gelsy')[0]
        def evaluate(a,jac=False):
            strain=factor*self.epsilon_elastic+self.coefficient_strain@a
            update,trials,D=self._local(strain,parent,jac)
            r=self.evaluation@a-update
            if not jac:return r,trials
            J=self.evaluation.copy()
            for i,block in enumerate(D):J[i*4:(i+1)*4]-=block@self.coefficient_strain[i*3:(i+1)*3]
            return r,trials,J
        def fun(a):
            r,_=evaluate(a);history.append(float(max(abs(r))));return r
        def jac(a):return evaluate(a,True)[2]
        if max(abs(fun(a0)))<=self.tolerance:a=a0;nfev=1
        else:
            result=least_squares(fun,a0,jac=jac,method='trf',tr_solver='lsmr',
                tr_options=dict(atol=1e-12,btol=1e-12,maxiter=3*len(a0)),
                max_nfev=self.maxiter,ftol=1e-13,xtol=1e-13,gtol=1e-13)
            a=result.x;nfev=result.nfev
        r,trials=evaluate(a);maximum=float(max(abs(r)))
        if maximum>self.tolerance:
            raise NonlinearError('OVERSAMPLED_CONSTITUTIVE_UNMET','Least-squares trial fails the original all-point root tolerance.',
                dict(maximum_residual=maximum,residual_history=history,coefficients=len(a),point_equations=len(r),parent_preserved=parent.fingerprint()==before))
        z=factor*self.zb+self.coefficient_boundary@a
        state=CoupledState(self.signature,z,tuple(t.state for t in trials),parent.factors+(float(factor),))
        checks=self.certify(state)
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('PHYSICAL_RESIDUAL_UNMET','Coefficient trial fails original physical gates.',checks)
        assert parent.fingerprint()==before
        return CoupledTrial(state,trials,before,dict(converged=True,factor=float(factor),iterations=nfev,
            residual_history=history+[maximum],coefficients=len(a),point_equations=len(r),seconds=time.perf_counter()-start,parent_preserved=True,**checks))
