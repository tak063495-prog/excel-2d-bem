"""Experimental mixed multiplier/rotation increment elimination for P5 Dense.

Flow directions define the first local coordinates. Independent stress
directions complete the exact return-map derivative when principal rotation
or a nonsmooth branch prevents pure multiplier elimination.
"""
import time
import numpy as np
from localization_diagnostics import OUT,write
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.constitutive_mc import PAIRS,vector,ConstitutiveError
from elasticbem.elastoplastic import CoupledState,CoupledTrial,NonlinearError


def mixed_step(problem,p,factor,parent,residual,trials):
    eps=factor*problem.epsilon_elastic+problem.S@p
    _,_,blocks=problem._local(eps,parent,True)
    bases=[];projectors=[];counts=[]
    for i,(trial,B) in enumerate(zip(trials,blocks)):
        par=problem.bindings[i][2];old=parent.plastic_states[i]
        stress_trial=par.elastic.stress(trial.state.strain-old.plastic_strain)
        _,V=np.linalg.eigh(stress_trial);V=V[:,::-1]
        columns=[];orthogonal=[];flow_count=0
        metric=np.array([1.,1.,1.,2.])
        for pair in trial.active_faces:
            face=PAIRS.index(pair)
            if trial.multipliers[face]<=1e-14:continue
            flow=V@np.diag(par.flow_normals[face])@V.T
            v=vector(par.elastic.stress(flow))[problem.pindices]/par.E
            remainder=v.copy()
            for u in orthogonal:remainder-=(u*metric)@remainder*u
            norm=np.sqrt((remainder*metric)@remainder)
            if norm>1e-11:
                columns.append(v);orthogonal.append(remainder/norm);flow_count+=1
        # Principal rotation contributes derivatives outside the flow span.
        for v in B.T:
            v=v.copy()
            for u in orthogonal:v-=(u*metric)@v*u
            norm=np.sqrt((v*metric)@v)
            if norm>1e-11:columns.append(v/norm);orthogonal.append(v/norm)
        U=np.array(columns).T if columns else np.empty((problem.kp,0))
        W=np.linalg.lstsq(np.sqrt(metric[:,None])*U,np.sqrt(metric[:,None])*B,rcond=None)[0] if len(columns) else np.empty((0,problem.ke))
        if np.linalg.norm(B-U@W)>1e-9*max(1.,np.linalg.norm(B)):
            raise NonlinearError('LOCAL_ELIMINATION_UNMET','Local derivative is outside the mixed basis.')
        bases.append(U);projectors.append(W);counts.append(dict(multiplier=flow_count,stress_fallback=U.shape[1]-flow_count))
    rank=sum(u.shape[1] for u in bases)
    U=np.zeros((problem.np,rank));W=np.zeros((rank,problem.ne));cursor=0
    for i,(u,w) in enumerate(zip(bases,projectors)):
        k=u.shape[1];U[i*problem.kp:(i+1)*problem.kp,cursor:cursor+k]=u
        W[cursor:cursor+k,i*problem.ke:(i+1)*problem.ke]=w;cursor+=k
    rhs=-W@(problem.S@residual)
    K=np.eye(rank)-W@problem.S@U
    try:q=np.linalg.solve(K,rhs) if rank else np.empty(0)
    except np.linalg.LinAlgError as exc:raise NonlinearError('SINGULAR_MULTIPLIER_SYSTEM','Mixed increment system is singular.') from exc
    step=-residual+U@q
    check=step.copy()+residual
    for i,B in enumerate(blocks):check[i*problem.kp:(i+1)*problem.kp]-=B@(problem.S[i*problem.ke:(i+1)*problem.ke]@step)
    error=float(np.linalg.norm(check)/max(np.linalg.norm(residual),1e-30))
    if error>1e-7:raise NonlinearError('MULTIPLIER_LINEAR_RESIDUAL','Mixed solve fails the original tensor tangent residual.')
    return step,dict(unknowns=rank,tensor_unknowns=problem.np,counts=counts,linear_residual=error)


class MultiplierProblem(BenchmarkProblem):
    def __init__(self,model):
        if model.get('dimension')!=2 or model.get('state','plane_strain')!='plane_strain' or model.get('nonlinear',{}).get('method')!='reduced_lu':
            raise ValueError('Multiplier prototype requires 2D plane strain with reduced LU.')
        super().__init__(model)
    def trial(self,factor,parent):
        self._check_parent(parent)
        if not np.isfinite(factor) or factor<0:raise ValueError('Finite nonnegative factor required.')
        if self.method!='reduced_lu' or self.d!=2:raise ValueError('Initial multiplier trial requires 2D reduced LU.')
        before=parent.fingerprint();start=time.perf_counter();p=self.plastic_vector(parent.plastic_states)
        history=[];linear=[]
        for iteration in range(self.maxiter+1):
            r,trials,z=self.reduced_residual(p,factor,parent)
            norm=float(np.max(abs(r)));history.append(norm)
            if norm<=self.tolerance:break
            if iteration==self.maxiter:raise NonlinearError('NONLINEAR_LIMIT','Mixed increment limit.',dict(residual_history=history,linear=linear))
            step,report=mixed_step(self,p,factor,parent,r,trials);linear.append(report)
            for cut in range(24):
                candidate=p+2.**(-cut)*step
                try:rr,_,_=self.reduced_residual(candidate,factor,parent)
                except (ConstitutiveError,NonlinearError):continue
                if np.linalg.norm(rr)<(1-1e-4*2.**(-cut))*np.linalg.norm(r):p=candidate;break
            else:raise NonlinearError('LINE_SEARCH_UNRESOLVED','Mixed increment rejected.',dict(residual_history=history,linear=linear))
        candidate=CoupledState(self.signature,z,tuple(t.state for t in trials),parent.factors+(float(factor),))
        checks=self.certify(candidate)
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('PHYSICAL_RESIDUAL_UNMET','Mixed trial fails original physical gates.',checks)
        assert parent.fingerprint()==before
        return CoupledTrial(candidate,trials,before,dict(converged=True,factor=float(factor),iterations=iteration,
            residual_history=history,seconds=time.perf_counter()-start,parent_preserved=True,linear=linear,**checks))


def manufactured_model(degree=0):
    from verify_polynomial_srm import column
    from elasticbem.meshes import Mesh
    model=column(degree);spec=model['regions'][0]
    spec['material'].update(c=2.,gamma=0.)
    mesh=Mesh(spec['vertices'],spec['elements'],2,2)
    strain=np.array([[.002,.0004],[.0004,-.003]])
    for bc in spec['boundary_conditions']:
        e=bc['elements'][0]
        bc.update(type=['u','u'],values=(mesh.x[mesh.nfield*e:mesh.nfield*(e+1)]@strain.T).tolist())
    return model


def verify(material=None,label='regression'):
    model=manufactured_model()
    if material:model['regions'][0]['material'].update(material)
    problem=MultiplierProblem(model);reference=BenchmarkProblem(model)
    a=problem.initial_state();b=reference.initial_state();rows=[];tangent_tests=[]
    for factor in (.25,.5,.75,1.,.5,.75):
        p=problem.plastic_vector(a.plastic_states)
        r,trials,_,J=problem.reduced_residual(p,factor,a,jacobian=True)
        if np.linalg.norm(r)>1e-10:
            step,detail=mixed_step(problem,p,factor,a,r,trials)
            exact=np.linalg.solve(J,-r)
            np.testing.assert_allclose(step,exact,rtol=1e-6,atol=1e-10)
            v=np.random.default_rng(129).normal(size=problem.np);v/=np.linalg.norm(v)
            h=1e-8
            plus=problem.reduced_residual(p+h*v,factor,a)[0]
            minus=problem.reduced_residual(p-h*v,factor,a)[0]
            error=float(np.linalg.norm((plus-minus)/(2*h)-J@v)/max(np.linalg.norm(J@v),1e-20))
            assert error<1e-5,error
            tangent_tests.append(dict(**detail,Jv_relative_error=error))
        ta=problem.trial(factor,a);tb=reference.trial(factor,b)
        a=problem.commit(a,ta);b=reference.commit(b,tb)
        np.testing.assert_allclose(a.boundary_unknown,b.boundary_unknown,rtol=1e-6,atol=1e-10)
        for x,y in zip(a.plastic_states,b.plastic_states):
            np.testing.assert_allclose(x.stress,y.stress,rtol=1e-6,atol=1e-8)
            np.testing.assert_allclose(x.plastic_strain,y.plastic_strain,rtol=1e-6,atol=1e-10)
        rows.append(ta.report)
    write(OUT/f'L3/{label}.json',dict(status='PASS',loading_unloading_reloading=rows,tangent_tests=tangent_tests))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
