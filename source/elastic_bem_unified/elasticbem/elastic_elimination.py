"""P5 fixed elastic elimination, reusable LU or matrix-free GMRES A^{-1}."""
import copy,hashlib,json,time,warnings
import numpy as np
from scipy.linalg import lu_factor,lu_solve,LinAlgWarning
from scipy.sparse.linalg import LinearOperator,gmres
from .elastoplastic import DenseElastoplasticProblem,CoupledState,CoupledTrial,NonlinearError
from .constitutive_mc import ConstitutiveError
from .gravity import boundary_rhs
from .precision import json_safe


def active_directions(J,residual):
    """Eliminate exact identity rows and restore their full Newton corrections."""
    active=np.flatnonzero((np.diag(J)!=1.) | (np.count_nonzero(J,axis=1)!=1))
    step=-residual.copy()
    if not len(active):
        yield 'elastic',step
        return
    reduced=J[np.ix_(active,active)]
    step[active]=0.
    rhs=-residual[active]-J[active]@step
    try:
        step[active]=np.linalg.solve(reduced,rhs)
        if np.isfinite(step).all():yield 'active_newton',step.copy()
    except np.linalg.LinAlgError:pass
    # Damped least-squares steps are only tried after exact Newton failed
    # the true residual line search. No trial is accepted from this model.
    try:U,s,Vt=np.linalg.svd(reduced,full_matrices=False)
    except np.linalg.LinAlgError:pass
    else:
        projected=U.T@rhs
        for ratio in (1e-5,1e-3,.1,1.):
            damping=max(1.,s[0])*ratio
            step[active]=Vt.T@((s/(s*s+damping*damping))*projected)
            yield 'active_damped',step.copy()
    gradient=J.T@residual
    action=J@gradient
    if action@action>0:
        yield 'residual_gradient',-gradient*((gradient@gradient)/(action@action))


class ReducedElastoplasticProblem(DenseElastoplasticProblem):
    def __init__(self,model,fixed_sources=None):
        method=model.get('nonlinear',{}).get('method','reduced_lu')
        active=model.get('nonlinear',{}).get('active_globalization',False)
        if not isinstance(active,bool) or active and method!='reduced_lu':raise ValueError('Active globalization requires a dense reduced tangent.')
        self.active_globalization=active
        if method not in ('reduced_lu','reduced_matrix_free'):raise ValueError('Unknown reduced method.')
        self.method=method;self.inner_log=[];self.factorizations=0
        specifications=model.get('regions')
        if not isinstance(specifications,list) or not any(isinstance(r,dict) and r.get('material',{}).get('model')=='mohr_coulomb' for r in specifications):
            raise ValueError('Reduced plastic coupling requires an MC region.')
        self._source_cache=None
        if fixed_sources is not None:
            identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
            signature=hashlib.sha256(json.dumps(json_safe(identity),sort_keys=True,separators=(',',':')).encode()).hexdigest()
            if not isinstance(fixed_sources,DenseElastoplasticProblem) or fixed_sources.signature!=signature:
                raise ValueError('Reusable plastic source maps require identical fixed model geometry/material/BC data.')
            # Copy only the fixed source maps. In particular a matrix-free
            # problem never retains the reference's global elastic matrix.
            self._source_cache=(fixed_sources.Q.copy(),fixed_sources.R.copy())
        config=model.get('nonlinear',{})
        self.inner_maxiter=config.get('inner_maxiter',200)
        if not isinstance(self.inner_maxiter,int) or self.inner_maxiter<1:raise ValueError('Positive inner_maxiter required.')
        super().__init__(model)

    def _assemble_sources(self):
        if self._source_cache is None:return super()._assemble_sources()
        Q,R=self._source_cache;self._source_cache=None
        if Q.shape!=(self.n,self.np) or R.shape!=(self.ne,self.np) or not np.isfinite(Q).all() or not np.isfinite(R).all():
            raise ValueError('Invalid reusable plastic source maps.')
        self.Q,self.R=Q,R

    def _assemble(self):
        start=time.perf_counter();self.L=np.empty((self.ne,self.n))
        self.gravity=[boundary_rhs(r['mesh'],r['mat'])[0] for r in self.regions]
        self.b=(np.concatenate([g.ravel() for g in self.gravity])-self.apply(self.u0,self.t0))/self.length
        self.known_strain=self._point_strains(self.u0,self.t0,True)
        self.A=self.actions.operator() if self.method=='reduced_matrix_free' else np.empty((self.n,self.n))
        for j in range(self.n):
            z=np.zeros(self.n);z[j]=self.length;u,t=self.decode(z)
            if self.method=='reduced_lu':self.A[:,j]=self.apply(u,t)/self.length
            self.L[:,j]=self._point_strains(u,t)
        self._assemble_sources()
        if self.method=='reduced_lu':
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',LinAlgWarning);self.lu=lu_factor(self.A)
            except (LinAlgWarning,np.linalg.LinAlgError,ValueError) as exc:
                raise NonlinearError('SINGULAR_ELASTIC_BLOCK','Cannot factor fixed elastic block.') from exc
            self.factorizations=1
            self.zb=self.elastic_inverse(self.b,1e-13)
            self.Zp=self.elastic_inverse(self.Q,1e-13)
            self.S=self.L@self.Zp+self.R
            self.epsilon_elastic=self.L@self.zb+self.known_strain
        self.assembly_seconds=time.perf_counter()-start

    def elastic_inverse(self,rhs,rtol=1e-13):
        rhs=np.asarray(rhs,float)
        if rhs.ndim==2:return np.column_stack([self.elastic_inverse(v,rtol) for v in rhs.T])
        if rhs.shape!=(self.n,) or not np.isfinite(rhs).all():raise ValueError('Finite elastic right-hand side required.')
        if not np.isfinite(rtol) or not 0<rtol<=1e-6:raise ValueError('Inner relative tolerance must be in (0,1e-6].')
        if not np.any(rhs):return np.zeros(self.n)
        if self.method=='reduced_lu':z=lu_solve(self.lu,rhs);info=0;iterations=0
        else:
            history=[]
            z,info=gmres(self.A,rhs,M=self.actions.preconditioner(),rtol=rtol,atol=0,
                         restart=min(100,self.n),maxiter=self.inner_maxiter,callback=history.append,callback_type='pr_norm')
            iterations=len(history)
        residual=float(np.linalg.norm(self.A@z-rhs)/max(np.linalg.norm(rhs),1e-300))
        self.inner_log.append(dict(rtol=float(rtol),relative_residual=residual,iterations=iterations,info=int(info)))
        if info!=0 or not np.isfinite(z).all() or not np.isfinite(residual) or residual>max(2*rtol,1e-12):
            raise NonlinearError('INNER_ELASTIC_UNMET','Fixed elastic inverse action did not meet its true residual.',self.inner_log[-1])
        return z

    def reduced_residual(self,p,factor,parent,rtol=1e-13,jacobian=False):
        if self.method=='reduced_lu':
            z=factor*self.zb+self.Zp@p;epsilon=factor*self.epsilon_elastic+self.S@p
        else:
            z=self.elastic_inverse(factor*self.b+self.Q@p,rtol)
            epsilon=self.L@z+self.R@p+factor*self.known_strain
        update,trials,derivatives=self._local(epsilon,parent,jacobian)
        if not jacobian:return p-update,trials,z
        if self.method=='reduced_lu' and self.active_globalization:
            J=np.eye(self.np)
            for i,D in enumerate(derivatives):
                if np.any(D):J[i*self.kp:(i+1)*self.kp]-=D@self.S[i*self.ke:(i+1)*self.ke]
            return p-update,trials,z,J
        B=np.zeros((self.np,self.ne))
        for i,D in enumerate(derivatives):B[i*self.kp:(i+1)*self.kp,i*self.ke:(i+1)*self.ke]=D
        if self.method=='reduced_lu':J=np.eye(self.np)-B@self.S
        else:
            # The inverse action is a nonsymmetric GMRES solve; no explicit
            # A, inverse, Schur matrix or CG iteration is constructed here.
            # Keep a consistent high-accuracy linear action for Krylov. The
            # looser outer residual inverse is not accurate enough to solve
            # this tangent system to 1e-9 (notably in gravity columns).
            def jv(v):return v-B@(self.L@self.elastic_inverse(self.Q@v,1e-13)+self.R@v)
            J=LinearOperator((self.np,self.np),matvec=jv,dtype=float)
        return p-update,trials,z,J

    def trial(self,factor,parent):
        self._check_parent(parent)
        if not np.isfinite(factor) or factor<0:raise ValueError('Finite nonnegative load factor required.')
        before=parent.fingerprint();p=self.plastic_vector(parent.plastic_states);history=[];start=time.perf_counter()
        inner_start=len(self.inner_log);last_norm=1.;strict=False;accepted_directions=[]
        for iteration in range(self.maxiter+1):
            # Inexact inverse solves tighten with the outer residual. Before
            # accepting a candidate both inverse and residual are recomputed
            # at the final tolerance, then independently certified physically.
            rtol=1e-13 if strict else min(1e-6,max(1e-13,.01*last_norm))
            try:residual,trials,z,J=self.reduced_residual(p,factor,parent,rtol,True)
            except ConstitutiveError as exc:raise NonlinearError(exc.code,str(exc),dict(parent_preserved=parent.fingerprint()==before)) from exc
            norm=float(np.max(abs(residual)));history.append(norm);last_norm=norm
            if norm<=self.tolerance:
                if self.method=='reduced_matrix_free' and not strict:
                    strict=True
                    try:residual,trials,z,J=self.reduced_residual(p,factor,parent,1e-13,True)
                    except ConstitutiveError as exc:raise NonlinearError(exc.code,str(exc),dict(parent_preserved=parent.fingerprint()==before)) from exc
                    norm=float(np.max(abs(residual)));history.append(norm);last_norm=norm
                if norm<=self.tolerance:break
            if iteration==self.maxiter:
                detail=dict(residual_history=history)
                if self.active_globalization:detail['accepted_directions']=accepted_directions
                raise NonlinearError('NONLINEAR_LIMIT','Reduced Newton limit; accepted history unchanged.',detail)
            if self.active_globalization:
                directions=active_directions(J,residual)
            elif self.method=='reduced_lu':
                try:step=np.linalg.solve(J,-residual)
                except np.linalg.LinAlgError as exc:raise NonlinearError('SINGULAR_JACOBIAN','Reduced tangent is singular; no collapse conclusion.') from exc
                directions=[('newton',step)]
            else:
                step,info=gmres(J,-residual,rtol=1e-9,atol=0,restart=min(self.np,100),maxiter=self.inner_maxiter)
                check=float(np.linalg.norm(J@step+residual)/max(np.linalg.norm(residual),1e-300))
                if info!=0 or not np.isfinite(check) or check>1e-7:
                    raise NonlinearError('INNER_TANGENT_UNMET','Reduced nonsymmetric Jv solve failed.',dict(info=int(info),relative_residual=check))
                directions=[('krylov',step)]
            for kind,step in directions:
                for cut in range(24):
                    candidate=p+step*2.**(-cut)
                    try:r,_,_=self.reduced_residual(candidate,factor,parent,1e-13 if strict else rtol)
                    except (ConstitutiveError,NonlinearError):continue
                    if np.linalg.norm(r)<(1-1e-4*2.**(-cut))*np.linalg.norm(residual):
                        p=candidate
                        if self.active_globalization:accepted_directions.append([kind,cut])
                        break
                else:continue
                break
            else:
                detail=dict(residual_history=history)
                if self.active_globalization:detail['accepted_directions']=accepted_directions
                raise NonlinearError('LINE_SEARCH_UNRESOLVED','No residual-decreasing reduced trial; no history committed.',detail)
        candidate=CoupledState(self.signature,z,tuple(t.state for t in trials),parent.factors+(float(factor),))
        try:checks=self.certify(candidate)
        except NonlinearError:raise
        except RuntimeError as exc:raise NonlinearError('PHYSICAL_QUADRATURE_UNMET',f'Final physical quadrature failed: {exc}; accepted history unchanged.') from exc
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('PHYSICAL_RESIDUAL_UNMET','Reduced iterate fails independent physical checks.',checks)
        assert parent.fingerprint()==before
        report=dict(converged=True,factor=float(factor),iterations=iteration,residual_history=history,seconds=time.perf_counter()-start,
                    parent_preserved=True,elastic_inverse_calls=len(self.inner_log)-inner_start,**checks)
        if self.active_globalization:report['accepted_directions']=accepted_directions
        return CoupledTrial(candidate,trials,before,report)

    def solve_path(self,factors,parent=None):
        regions,u,t,report=super().solve_path(factors,parent)
        report.update(coupling=self.method,elastic_factorizations=self.factorizations,elastic_inverse_calls=len(self.inner_log),
                      explicit_global_boundary_matrix=self.method=='reduced_lu',explicit_reduced_tangent=self.method=='reduced_lu',
                      inner_residual_max=max([r['relative_residual'] for r in self.inner_log] or [0.]))
        return regions,u,t,report
