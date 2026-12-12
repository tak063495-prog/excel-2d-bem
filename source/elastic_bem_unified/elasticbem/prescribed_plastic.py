"""Opt-in 2D bonded plastic BEM with fixed polygonal pressure/body fields.

The prescribed field has no hydraulic unknowns. Scalar path 0..1 applies
gravity/water; 1..2 adds surface surcharge. Strength reduction builds a new
material problem while keeping the imported pressure and load at their values.
"""
import copy,time,warnings
from dataclasses import replace
import numpy as np
from scipy.linalg import lu_factor,LinAlgWarning,solve,cho_factor,cho_solve
from .adaptive_problem import AdaptiveProblem
from .elastoplastic import NonlinearError,_elastic_strain,CoupledState,CoupledTrial
from .constitutive_mc import ConstitutiveError
from .model import build
from .constitutive_mc import vector
from .interior_maps import BoundaryStrainMap
from .analytic_sources2d import constant_body_fields,constant_source_displacement,constant_source_fields
from .plastic_integrals import source_displacement,source_fields
from .body_patches import interior_sources,interior_fields,resultant
from .precision import QuadraturePolicy,fields
from .equilibrium import balance_rhs
from .plastic_support import SupportCell


class PrescribedPlasticProblem(AdaptiveProblem):
    allows_prescribed_pressure=True

    def __init__(self,model):
        if model.get('dimension')!=2 or model.get('state','plane_strain')!='plane_strain' or model.get('coupling_mode')!='prescribed_pressure':
            raise ValueError('Explicit prescribed-pressure 2D plane-strain model required.')
        if model.get('adaptive_support') is not None:
            raise ValueError('Prescribed-pressure coupling currently uses a fixed support partition.')
        if any(i.get('contact',False) for i in model.get('interfaces',[])):
            raise ValueError('Continuum plasticity uses bonded interfaces; contact cuts are a separate solver.')
        if any('body_patches' not in r for r in model['regions']):
            raise ValueError('Every prescribed-pressure region requires its complete body-patch partition.')
        self._body_cache={};self.body_checks=[]
        normalized=copy.deepcopy(model)
        normalized.setdefault('nonlinear',{})['method']='reduced_lu'
        super().__init__(normalized)

    def _build_boundary(self,model):return build(model,body_patches_allowed=True)

    def _support_cells(self,r,supports):
        # Use the actual prepared host, retaining small genuine corners.
        # The generic P6 collinear simplifier is intentionally not used here.
        from shapely.geometry import Polygon
        from shapely.ops import unary_union
        cells=[];polygons=[];host=r['body_patch_domain'];scale=r['mesh'].scale
        for support in supports:
            if support.get('degree',0)!=0:raise ValueError('Prescribed plastic cells require constant states.')
            cell=SupportCell(support['vertices'],r['name']);polygon=Polygon(cell.vertices)
            tolerance=1e-10*cell.measure+128*np.finfo(float).eps*scale**2
            if polygon.difference(host).area>tolerance:raise ValueError('Plastic support crosses its prescribed host boundary.')
            cells.append(cell);polygons.append(polygon)
        union=unary_union(polygons);tolerance=1e-10*max(host.area,scale**2)
        if sum(p.area for p in polygons)-union.area>tolerance:raise ValueError('Plastic support cells overlap.')
        if host.symmetric_difference(union).area>tolerance:raise ValueError('Plastic supports do not cover their complete host.')
        return cells

    @staticmethod
    def components(factor):
        if not np.isfinite(factor) or not 0<=factor<=2:raise ValueError('Staged path factor must be in [0,2].')
        return min(factor,1.),max(0.,factor-1.)

    def _body(self,k,points):
        points=np.asarray(points,float);key=(k,points.shape,points.tobytes())
        if key in self._body_cache:return self._body_cache[key]
        r=self.regions[k];u=np.zeros((len(points),2));s=np.zeros((len(points),3,3));ue=np.zeros(len(points));se=np.zeros(len(points))
        for patch in r['body_patches']:
            result=constant_body_fields(points,patch['polygon'].exterior.coords,r['mat'],patch['mat'].body_force)
            u+=result.displacement;s+=result.stress
            ue+=np.array([x['displacement_roundoff_estimate_m'] for x in result.reports])
            se+=np.array([x['stress_roundoff_estimate_kPa'] for x in result.reports])
        if np.max(ue,initial=0)>1e-12 or np.max(se,initial=0)>1e-7:
            raise NonlinearError('KNOWN_BODY_ROUNDOFF_UNMET','Known body potential roundoff budget exceeded.')
        self._body_cache[key]=(u,s)
        return u,s

    def _point_strains(self,uu,tt,gravity=False):
        out=np.zeros((self.m,self.ke))
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:continue
            if k not in self._strain_maps:
                mesh=copy.copy(r['mesh']);mesh.requires_body_patch_sources=False
                scale=max([s for kind,nodes,c,s in self.groups if any(a==k for a,i in nodes)] or [r['mat'].E/r['mesh'].scale])
                self._strain_maps[k]=BoundaryStrainMap(self._cell_points(ids),mesh,r['mat'],self.length,scale*self.length,stress_tol=1e-7,max_levels=9,high_precision_fallback=True)
            value=self._strain_maps[k].apply(uu[k],tt[k]).reshape(len(ids),self.ke)
            if gravity:
                _,stress=self._body(k,self._cell_points(ids));strain=_elastic_strain(stress,r['mat'])
                value+=np.array([vector(x)[self.eindices] for x in strain])
            out[ids]=value
        return out.ravel()

    def _assemble_sources(self):
        super()._assemble_sources()
        offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        for k,r in enumerate(self.regions):
            if 'equilibrium' not in r:continue
            rows=slice(offsets[k],offsets[k+1]);q=r['equilibrium']['q']
            self.Q[rows]-=q@(q.T@self.Q[rows])

    def _assemble(self):
        start=time.perf_counter();self.L=np.empty((self.ne,self.n));self.gravity=[]
        for k,r in enumerate(self.regions):
            value,_=self._body(k,r['mesh'].x)
            self.gravity.append(balance_rhs(r,value))
        self.surface_u=[u.copy() for u in self.u0]
        self.surface_t=[];self.water_t=[]
        for k,r in enumerate(self.regions):
            surface=np.where(r['mask'],0.,r['values']).copy()
            for i in range(len(surface)):
                if (k,i) in self.paired:surface[i]=0
            self.surface_t.append(surface);self.water_t.append(self.t0[k]-surface)
        zero=[np.zeros_like(u) for u in self.u0]
        self.b=(np.concatenate([v.ravel() for v in self.gravity])-self.apply(zero,self.water_t))/self.length
        self.b_surface=-self.apply(self.surface_u,self.surface_t)/self.length
        self.known_strain=self._point_strains(zero,self.water_t,True)
        known_surface=self._point_strains(self.surface_u,self.surface_t)
        self.A=np.empty((self.n,self.n))
        for j in range(self.n):
            z=np.zeros(self.n);z[j]=self.length;u,t=self.decode(z)
            self.A[:,j]=self.apply(u,t)/self.length;self.L[:,j]=self._point_strains(u,t)
        self._assemble_sources()
        try:
            with warnings.catch_warnings():warnings.simplefilter('error',LinAlgWarning);self.lu=lu_factor(self.A)
        except (LinAlgWarning,ValueError,np.linalg.LinAlgError) as exc:raise NonlinearError('SINGULAR_ELASTIC_BLOCK','Cannot factor prescribed-pressure BEM boundary block.') from exc
        self.factorizations=1;self.zb=self.elastic_inverse(self.b,1e-13);self.zb_surface=self.elastic_inverse(self.b_surface,1e-13)
        self.Zp=self.elastic_inverse(self.Q,1e-13);self.S=self.L@self.Zp+self.R
        self.epsilon_elastic=self.L@self.zb+self.known_strain
        self.epsilon_surface=self.L@self.zb_surface+known_surface
        elastic_blocks=[]
        from .constitutive_mc import tensor
        for _,_,parameters in self.bindings:
            elastic_blocks.append(np.column_stack([vector(parameters.elastic.stress(tensor(np.eye(6)[j])))[self.pindices] for j in self.eindices])/parameters.E)
        self.elastic_correction=np.einsum('iab,ibj->iaj',np.asarray(elastic_blocks),self.S.reshape(self.m,self.ke,self.np)).reshape(self.np,self.np)
        self.assembly_seconds=time.perf_counter()-start

    def reduced_residual(self,p,factor,parent,rtol=1e-13,jacobian=False):
        g,q=self.components(factor)
        z=g*self.zb+q*self.zb_surface+self.Zp@p
        epsilon=g*self.epsilon_elastic+q*self.epsilon_surface+self.S@p
        update,trials,derivatives=self._local(epsilon,parent,jacobian)
        if not jacobian:return p-update,trials,z
        B=np.zeros((self.np,self.ne))
        for i,D in enumerate(derivatives):B[i*self.kp:(i+1)*self.kp,i*self.ke:(i+1)*self.ke]=D
        return p-update,trials,z,np.eye(self.np)-B@self.S

    def boundary_fields(self,state):
        g,q=self.components(state.factor);u,t=self.decode(state.boundary_unknown*self.length)
        return [a+q*b for a,b in zip(u,self.surface_u)],[a+g*b+q*c for a,b,c in zip(t,self.water_t,self.surface_t)]

    def _certify_source_displacement(self,points,cell,P,mat):
        value,error=constant_source_displacement(points,cell,P,mat)
        ids=self._source_samples(points,cell)
        try:reference,_=source_displacement(points[ids],cell,P,mat,rtol=1e-12,atol=1e-14,max_level=8)
        except RuntimeError:
            from .plastic_reference_mp import displacement
            reference,_=displacement(points[ids],cell,P,mat)
        difference=np.linalg.norm(value[ids]-reference,axis=1)
        if np.all(difference<=1e-13+1e-10*np.linalg.norm(reference,axis=1)+error[ids]):
            self._independent_source_checks.append(dict(points=len(ids),u=float(max(difference))))
            return value
        from .plastic_reference_mp import displacement
        reference,check=displacement(points[ids],cell,P,mat)
        difference=np.linalg.norm(value[ids]-reference,axis=1)
        if np.all(difference<=1e-13+1e-10*np.linalg.norm(reference,axis=1)+error[ids]):
            self._independent_source_checks.append(dict(points=len(ids),u=float(max(difference)),reference=check))
            return value
        # Refine the actual source integral rather than accepting a larger
        # discrepancy or changing any final physical residual tolerance.
        self._full_source_fallbacks+=1
        value,_=source_displacement(points,cell,P,mat,rtol=1e-12,atol=1e-14,max_level=8)
        return value

    def _certify_source_stress(self,points,cell,P,mat):
        value=constant_source_fields(points,cell,P,mat);ids=self._source_samples(points,cell)
        reference=source_fields(points[ids],cell,P,mat,rtol=1e-12,u_atol=1e-14,stress_atol=1e-10,max_level=8).stress
        difference=np.linalg.norm(value.stress[ids]-reference,axis=(1,2))
        error=np.array([x['stress_roundoff_estimate_kPa'] for x in value.reports])
        if np.all(difference<=1e-8+1e-10*np.linalg.norm(reference,axis=(1,2))+error[ids]):
            self._independent_source_checks.append(dict(points=len(ids),stress=float(max(difference))))
            return value.stress
        self._full_source_fallbacks+=1
        return source_fields(points,cell,P,mat,rtol=1e-12,u_atol=1e-14,stress_atol=1e-10,max_level=8).stress

    def trial(self, factor, parent, *, previous=None):
        """Use a guarded secant seed only within the same loading stage.

        Only the Newton unknown is extrapolated. Both the residual and the
        final constitutive update always start from the committed parent.
        """
        self._check_parent(parent)
        self.components(factor)
        seed = self.plastic_vector(parent.plastic_states)
        if previous is None:
            return self._solve_trial(factor, parent, seed)
        self._check_parent(previous)
        if previous.factors + (parent.factor,) != parent.factors:
            raise ValueError("Secant seed requires consecutive committed load steps")
        step = parent.factor - previous.factor
        if (step <= 0 or not parent.factor < factor <= parent.factor + 2*step
                or previous.factor < 1 < factor):
            return self._solve_trial(factor, parent, seed)
        increment = seed - self.plastic_vector(previous.plastic_states)
        if not np.any(increment):
            return self._solve_trial(factor, parent, seed)
        ratio = (factor - parent.factor) / step
        predicted = seed + ratio*increment
        original = self.reduced_residual(seed, factor, parent)[0]
        info = dict(used=False, ratio=ratio, original_max=float(np.max(abs(original))))
        try:
            residual = self.reduced_residual(predicted, factor, parent)[0]
            if np.isfinite(residual).all():
                info["predicted_max"] = float(np.max(abs(residual)))
                if (info["predicted_max"] < info["original_max"]
                        and np.linalg.norm(residual) < np.linalg.norm(original)):
                    result = self._solve_trial(factor, parent, predicted)
                    result.report["load_predictor"] = dict(info, used=True)
                    return result
        except (ConstitutiveError, NonlinearError) as error:
            # A rejected predictor is never committed or used as the next seed.
            info["retry_from_parent"] = getattr(error, "code", type(error).__name__)
        result = self._solve_trial(factor, parent, seed)
        result.report["load_predictor"] = info
        return result

    def _continuation_seed(self, factor, parent, trace):
        """Find a restart vector, never a committable state.

        Follow R(p) + mu*(p-p_parent) = 0 towards mu=0. The temporary
        term acts on the Newton unknown only, not the material update.
        All evaluations use the same load, strength and committed history.
        """
        origin = self.plastic_vector(parent.plastic_states)
        p = origin.copy()
        for mu in (.1, .03, .01, .003, .001):
            while True:
                raw, _, _, jac = self.reduced_residual(p, factor, parent, jacobian=True)
                residual = raw + mu*(p-origin)
                if np.max(abs(residual)) <= self.tolerance:
                    trace["stages"].append(dict(mu=mu, iterations=trace["iterations"],
                        auxiliary_max=float(np.max(abs(residual))), original_max=float(np.max(abs(raw)))))
                    break
                if trace["iterations"] >= 40:
                    return None
                trace["iterations"] += 1
                jac[np.diag_indices_from(jac)] += mu
                with warnings.catch_warnings():
                    warnings.simplefilter("error", LinAlgWarning)
                    direction = solve(jac, -residual)
                old = np.linalg.norm(residual)
                for cut in range(10):
                    candidate = p + 2.**(-cut)*direction
                    try:
                        trial = self.reduced_residual(candidate, factor, parent)[0]
                    except (ConstitutiveError, NonlinearError):
                        continue
                    if np.linalg.norm(trial + mu*(candidate-origin)) < old:
                        p = candidate
                        break
                else:
                    return None
        return p, raw

    def _solve_trial(self, factor, parent, p):
        """Semismooth Newton with residual-based damped least-squares recovery.

        Damping changes only a correction direction. It never changes the
        material map, load, residual or independent physical acceptance gate.
        """
        self._check_parent(parent);self.components(factor);before=parent.fingerprint()
        history=[];corrections=[];start=time.perf_counter()
        recovery = dict(attempted=False, used=False, iterations=0, stages=[])
        for iteration in range(self.maxiter+1):
            residual,trials,z,J=self.reduced_residual(p,factor,parent,jacobian=True)
            norm=float(np.max(abs(residual)));history.append(norm)
            callback=getattr(self,'progress_callback',None)
            if callback is not None:callback(dict(path_factor=float(factor),iteration=iteration,residual=norm,seconds=time.perf_counter()-start))
            if norm<=self.tolerance:break
            if iteration + recovery["iterations"] >= self.maxiter:
                raise NonlinearError('NONLINEAR_LIMIT', 'Prescribed plastic iteration limit; no collapse conclusion.',
                                     dict(residual_history=history, corrections=corrections, continuation=recovery))
            old=float(np.linalg.norm(residual));best=None;normal=None;gradient=None
            strategies=[('newton',0.),*[('elastic',d) for d in [.0001,.001,.01,.1,1.]],*[('least_squares',d) for d in [1e-10,1e-8,1e-6,1e-4,1e-2,1.,100.]]]
            for strategy,damping in strategies:
                try:
                    if strategy!='least_squares':
                        correction=J if strategy=='newton' else J+damping*self.elastic_correction
                        with warnings.catch_warnings():warnings.simplefilter('error',LinAlgWarning);direction=solve(correction,-residual)
                        if np.linalg.norm(correction@direction+residual)>1e-7*max(old,1e-30):continue
                    else:
                        if normal is None:normal=J.T@J;gradient=J.T@residual
                        diagonal=max(float(np.max(np.diag(normal))),1.)
                        direction=cho_solve(cho_factor(normal+damping*diagonal*np.eye(self.np)),-gradient)
                except (np.linalg.LinAlgError,LinAlgWarning,ValueError):continue
                for cut in range(24):
                    alpha=2.**(-cut);candidate=p+alpha*direction
                    try:r,_,_=self.reduced_residual(candidate,factor,parent)
                    except (ConstitutiveError,NonlinearError):continue
                    measure=float(np.linalg.norm(r))
                    if measure<(1-1e-4*alpha)*old:
                        if best is None or measure<best[0]:best=(measure,candidate,damping,alpha,strategy)
                        break
                if best is not None and best[2]==0 and best[3]>=.25:break
                if best is not None and best[2]>0 and best[3]>=.25 and best[0]<.9*old:break
            # Repeated tiny line-search steps can strand a Newton iteration
            # at a change of active faces. Allow one bounded restart. Charge
            # its auxiliary iterations to the existing nonlinear budget.
            stagnant = len(corrections) >= 4 and old >= .9*corrections[-4]["residual_norm"]
            if ((best is None or stagnant) and not recovery["attempted"]
                    and self.maxiter - iteration >= 50):
                recovery["attempted"] = True
                try:
                    restart = self._continuation_seed(factor, parent, recovery)
                except (ConstitutiveError, NonlinearError, np.linalg.LinAlgError, LinAlgWarning) as error:
                    recovery["error"] = getattr(error, "code", type(error).__name__)
                    restart = None
                if restart is not None:
                    candidate, raw = restart
                    measure = float(np.linalg.norm(raw))
                    if np.max(abs(raw)) < norm and measure < (best[0] if best is not None else old):
                        best = (measure, candidate, 0., 1., "continuation_seed")
                        recovery["used"] = True
            # A remote root must never displace a still-descending local
            # step. Only search once the original line search would reject.
            if best is None and recovery["attempted"] and "branch_search" not in recovery:
                from .plastic_branch import branch_seed
                search = {}
                alternative = branch_seed(self, factor, parent, search)
                if search:
                    recovery["branch_search"] = search
                if alternative is not None:
                    candidate, raw = alternative
                    measure = float(np.linalg.norm(raw))
                    if measure < old:
                        best = (measure, candidate, 0., 1., "branch_seed")
                        search["used"] = True
            if best is None:
                raise NonlinearError('LINE_SEARCH_UNRESOLVED', 'No decreasing original residual after Newton and damped corrections.',
                                     dict(residual_history=history, corrections=corrections, continuation=recovery))
            p=best[1];corrections.append(dict(strategy=best[4],damping=best[2],alpha=best[3],residual_norm=best[0]))
        candidate=CoupledState(self.signature,z,tuple(t.state for t in trials),parent.factors+(float(factor),))
        checks=self.certify(candidate)
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('PHYSICAL_RESIDUAL_UNMET','Prescribed plastic root failed independent physical checks.',checks)
        assert parent.fingerprint()==before
        report=dict(converged=True,factor=float(factor),iterations=iteration,residual_history=history,corrections=corrections,
                    seconds=time.perf_counter()-start,parent_preserved=True,**checks)
        if recovery["attempted"]:
            report["continuation"] = recovery
            report["iterations_including_continuation"] = iteration + recovery["iterations"]
            if recovery.get("branch_search", {}).get("used"):
                report["branch_review_required"] = True
                report["max_equivalent_plastic_strain"] = float(max(
                    item.equivalent_plastic_strain for item in candidate.plastic_states))
        return CoupledTrial(candidate,trials,before,report)

    def certify(self,state):
        self._independent_source_checks=[];self._full_source_fallbacks=0
        uu,tt=self.boundary_fields(state);g,q=self.components(state.factor)
        boundary=constitutive=local_residual=raw_max=0.;effective_force=np.zeros(2);total_force=np.zeros(2);force_scale=0.;worst=None;effective_moment=total_moment=0.
        for accepted,(_,cell,p) in zip(state.plastic_states,self.bindings):
            scale=max(1.,p.c,np.linalg.norm(accepted.stress));principal=np.linalg.eigvalsh(accepted.stress)[::-1]
            local_residual=max(local_residual,float(np.linalg.norm(p.elastic.stress(accepted.strain-accepted.plastic_strain)-accepted.stress)/scale),float(max(0.,np.max(p.yield_normals@principal-p.intercept))/scale),float(abs(accepted.strain[2,2])))
        for k,r in enumerate(self.regions):
            mesh=r['mesh'];sources=self.sources(state,k);source=np.zeros_like(mesh.x)
            for cell,P in sources:source+=self._certify_source_displacement(mesh.x,cell,P,r['mat'])
            raw_source=source.copy();info=r.get('equilibrium')
            if info is not None:
                source=(source.ravel()-info['q']@(info['q'].T@source.ravel())).reshape(source.shape)
            Hu=r['op'].apply(np.zeros_like(tt[k]),uu[k]);minusGt=r['op'].apply(-tt[k],np.zeros_like(uu[k]));body=g*self.gravity[k]
            scale=max(np.linalg.norm(Hu)+np.linalg.norm(minusGt)+np.linalg.norm(body)+np.linalg.norm(source),self.length*1e-12)
            boundary=max(boundary,float(np.linalg.norm(Hu+minusGt-body-source)/scale))
            if info is not None:
                raw=info['rawH']@uu[k].ravel()-info['rawG']@tt[k].ravel()-g*info['raw_gravity']-raw_source.ravel()
                raw_max=max(raw_max,float(np.linalg.norm(raw)/scale))
            ids=self.region_cells[k]
            if ids:
                points=self._cell_points(ids);plain=copy.copy(mesh);plain.requires_body_patch_sources=False
                _,stress,reports=fields(points,plain,r['mat'],uu[k],tt[k],QuadraturePolicy(displacement_tol=1e-12,stress_tol=1e-7,max_points=2000000))
                if not all(x['converged'] for x in reports):raise NonlinearError('POINT_QUADRATURE_UNMET','Prescribed plastic boundary field quadrature failed.')
                _,known=self._body(k,points);stress+=g*known
                if k not in {x['region'] for x in self.body_checks}:
                    sample=np.unique([0,len(points)-1,len(points)//2]);_,reference,_=interior_sources(r,points[sample],QuadraturePolicy(displacement_tol=1e-12,stress_tol=1e-7,max_points=2000000))
                    error=float(np.max(np.linalg.norm(reference-known[sample],axis=(1,2))))
                    if error>2e-7:raise NonlinearError('INDEPENDENT_KNOWN_BODY_UNMET','Analytic/adaptive known body stress check failed.')
                    self.body_checks.append(dict(region=k,samples=len(sample),stress_difference_kPa=error))
                for cell,P in sources:stress+=self._certify_source_stress(points,cell,P,r['mat'])
                for j,i in enumerate(ids):
                    expected=state.plastic_states[i].stress;scale=max(1.,np.linalg.norm(expected),self.bindings[i][2].c)
                    error=float(np.linalg.norm(stress[j]-expected)/scale)
                    if error>constitutive:
                        constitutive=error;worst=dict(region=k,cell=i,point=points[j].tolist(),expected_effective_stress=expected.tolist(),field_effective_stress=stress[j].tolist(),normalization_kPa=scale)
            param,w=mesh.regular_rule(16);N=mesh.shape(param);ef=np.zeros(2);tf=np.zeros(2)
            for e in range(mesh.ne):
                x,j,n=mesh.geometry(e,param);traction=N@tt[k][mesh.nfield*e:mesh.nfield*(e+1)]
                pressure=N@r['patch_pressure'][mesh.nfield*e:mesh.nfield*(e+1)]
                total=traction-g*pressure[:,None]*n;ef+=(w*j)@traction;tf+=(w*j)@total
                effective_moment+=float((w*j)@(x[:,0]*traction[:,1]-x[:,1]*traction[:,0]))
                total_moment+=float((w*j)@(x[:,0]*total[:,1]-x[:,1]*total[:,0]))
                force_scale+=float((w*j)@np.linalg.norm(total,axis=1))
            effective_force+=ef+g*resultant(r)[:2]
            effective_moment+=g*resultant(r)[2]
            weight=sum(p['polygon'].area*p['gamma_total'] for p in r['body_patches'])
            total_force+=tf+np.array([0.,-g*weight]);force_scale+=g*weight
            total_moment-=g*sum(p['polygon'].area*p['gamma_total']*p['polygon'].centroid.x for p in r['body_patches'])
        # A 1 kN absolute normalization avoids dividing roundoff by the
        # vanishing traction of a stress-free plastic patch test.
        normalization=max(force_scale,1.)
        moment_error=max(abs(effective_moment),abs(total_moment))/max(self.length,1.)
        error=max(np.linalg.norm(effective_force),np.linalg.norm(total_force),moment_error)/normalization
        return dict(boundary_residual=boundary,constitutive_stress_residual=constitutive,local_state_residual=local_residual,
            relative_force_imbalance=float(error),force_normalization_kN=float(normalization),force_imbalance_kN=total_force.tolist(),effective_force_imbalance_kN=effective_force.tolist(),
            total_moment_imbalance_kNm=float(total_moment),effective_moment_imbalance_kNm=float(effective_moment),relative_moment_imbalance=float(moment_error/normalization),
            raw_collocation_relative_max=raw_max,known_body_independent_checks=self.body_checks,
            constitutive_worst_point=worst,
            independent_P2_sample_checks=sum(x['points'] for x in self._independent_source_checks))

    def export_regions(self,state):
        regions=super().export_regions(state)
        for r in regions:r['load_factor']=self.components(state.factor)[0]
        return regions

    def solve_path(self,factors,parent=None):
        regions,u,t,report=super().solve_path(factors,parent)
        state=regions[0]['coupled_history'];g,q=self.components(state.factor)
        report['coupling']='prescribed_pressure_reduced_lu'
        report['load_components']=dict(gravity_and_water=g,surface=q)
        report['interface_effective_traction_jump_max']=report['interface_traction_imbalance_max']
        report['interface_traction_imbalance_max']=float(max([np.max(abs(t[a][i]-g*self.water_t[a][i]+t[b][j]-g*self.water_t[b][j])) for a,i,b,j in self.pairs] or [0.]))
        return regions,u,t,report
