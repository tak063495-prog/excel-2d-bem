"""P4 fixed-cell dense monolithic elastoplastic BEM reference.

Boundary unknowns and constant cell eigenstress are solved together; no elastic
block elimination is used here. Geometry/BC types/C remain fixed in a problem.
"""
import copy
from dataclasses import dataclass,replace
import hashlib,json,time
import numpy as np
from scipy.spatial import ConvexHull
from .model import build,BoundaryActions
from .material import Material
from .precision import fields,json_safe
from .gravity import boundary_rhs,measure
from .operators import available_memory
from .plastic_support import SupportCell,PolynomialStress,validate_supports
from .plastic_integrals import source_fields,source_displacement
from .constitutive_mc import MCParameters,PlasticState,ConstitutiveError,integrate,commit_trial,vector,tensor


class NonlinearError(RuntimeError):
    def __init__(self,code,message,report=None):
        super().__init__(message);self.code=code;self.report=report or {}


@dataclass(frozen=True)
class CoupledState:
    signature: str
    boundary_unknown: np.ndarray
    plastic_states: tuple
    factors: tuple=()

    def __post_init__(self):
        value=np.array(self.boundary_unknown,float,copy=True)
        if value.ndim!=1 or not np.isfinite(value).all(): raise ValueError('Finite boundary-state vector required.')
        value.setflags(write=False);object.__setattr__(self,'boundary_unknown',value)
        object.__setattr__(self,'plastic_states',tuple(self.plastic_states));object.__setattr__(self,'factors',tuple(self.factors))
        if any(not np.isfinite(v) or v<0 for v in self.factors): raise ValueError('Finite nonnegative load history required.')
    @property
    def factor(self): return self.factors[-1] if self.factors else 0.
    def fingerprint(self):
        h=hashlib.sha256(self.signature.encode());h.update(self.boundary_unknown.tobytes())
        h.update(np.asarray(self.factors,dtype=float).tobytes())
        for state in self.plastic_states:h.update(state.fingerprint().encode())
        return h.hexdigest()
    def to_dict(self):
        return dict(version=1,signature=self.signature,boundary_unknown=self.boundary_unknown.tolist(),
                    plastic_states=[s.to_dict() for s in self.plastic_states],factors=list(self.factors),fingerprint=self.fingerprint())


@dataclass(frozen=True)
class CoupledTrial:
    candidate: CoupledState
    local_trials: tuple
    parent_fingerprint: str
    report: dict


def _elastic_strain(stress,mat):
    return (1+mat.nu)/mat.E*stress-mat.nu/mat.E*np.trace(stress,axis1=-2,axis2=-1)[...,None,None]*np.eye(3)


class DenseElastoplasticProblem:
    def __init__(self,model):
        self.model=copy.deepcopy(model);model=self.model
        self.d=model['dimension'];self.state=model.get('state','plane_strain') if self.d==2 else 'three_dimensional'
        if self.d not in (2,3) or not isinstance(model.get('regions'),list) or not model['regions']:
            raise ValueError('Dimension 2/3 and nonempty regions required.')
        supports=[s for region in model.get('regions',[]) for s in region.get('plastic_support',[])]
        self.relocated=any('virgin_collocation_point' in s for s in supports)
        if self.relocated and (model.get('dimension')!=2 or any(s.get('degree',0)!=0 or 'history_point' in s for s in supports)):
            raise ValueError('Relocated virgin collocation requires 2D P0 supports without retained history points.')
        if self.relocated and (model.get('nonlinear',{}).get('method')=='reduced_fmm' or
                               model.get('solver',{}).get('backend')=='fmm' or
                               (model.get('adaptive_support') or {}).get('enabled','adaptive_support' in model)):
            raise ValueError('Virgin collocation has been verified for fixed dense supports only.')
        self._validate_backend(model)
        if model.get('coupling_mode') not in (None,'dry') or model.get('hydraulic_active',False):
            raise ValueError('Hydraulic coupling is not implemented in P4.')
        elastic_model=copy.deepcopy(model);elastic_model.setdefault('solver',{})['backend']='dense'
        for spec in elastic_model['regions']:
            if spec['material'].get('model','elastic') not in ('elastic','mohr_coulomb'):raise ValueError('Unsupported material model.')
            if spec['material'].get('hydraulic_active',False):raise ValueError('Hydraulic materials are not implemented in P4.')
            spec['material']['model']='elastic'
        self.regions,self.pairs,self.paired=self._build_boundary(elastic_model)
        self.length=max(r['mesh'].scale for r in self.regions)
        self.n=sum(self.d*len(r['mesh'].x) for r in self.regions)
        self.pindices=[0,1,2,3] if self.d==2 else list(range(6))
        self.eindices=[0,1,3] if self.d==2 else list(range(6))
        self.kp=len(self.pindices);self.ke=len(self.eindices)
        self.bindings=[];self.region_cells=[[] for _ in self.regions]
        for index,(r,spec) in enumerate(zip(self.regions,model['regions'])):
            r['spec']=spec;material=spec['material'];supports=spec.get('plastic_support',[])
            if material.get('model','elastic')=='elastic':
                if supports:raise ValueError('Plastic supports require an MC region.')
                continue
            if not supports:raise ValueError('P4 MC regions require a full fixed support partition.')
            parameters=MCParameters(material['E'],material['nu'],material['c'],material['phi_deg'],material.get('psi_deg',0.),material.get('tensile_strength'))
            cells=self._support_cells(r,supports)
            for cell in cells:
                self.region_cells[index].append(len(self.bindings));self.bindings.append((index,cell,parameters))
        self.m=len(self.bindings);self.np=self.m*self.kp;self.ne=self.m*self.ke
        controls=model.get('nonlinear',{});maximum=controls.get('max_unknowns',2000)
        if not isinstance(maximum,int) or maximum<1 or self.n+self.np>maximum:raise MemoryError('P4 dense coupled unknown limit exceeded.')
        required=24*(self.n+self.np)**2+8*self.n**2+16*self.n*self.np+8*self.ne*(self.n+self.np)
        budget=self.regions[0]['selection']['model_memory_budget_MB']*1024**2
        baseline=sum(r['selection']['dense_estimated_MB']*1024**2 for r in self.regions)
        if baseline+required>budget or required>.6*available_memory():raise MemoryError('Dense nonlinear system exceeds model memory budget.')
        self.maxiter=controls.get('maxiter',40);self.tolerance=controls.get('tolerance',1e-12)
        if not isinstance(self.maxiter,int) or self.maxiter<1 or not np.isfinite(self.tolerance) or not 0<self.tolerance<=1e-10:
            raise ValueError('P4 requires positive iterations and nonlinear tolerance <=1e-10.')
        self._groups();self._assemble()
        identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
        self.signature=hashlib.sha256(json.dumps(json_safe(identity),sort_keys=True,separators=(',',':')).encode()).hexdigest()

    def _validate_backend(self,model):
        if model.get('solver',{}).get('backend','auto') not in ('auto','dense'):
            raise ValueError('P4 plastic coupling supports dense only; plastic FMM is P7.')

    def _build_boundary(self,model):return build(model)

    def _cell_points(self,ids):
        if not self.relocated:return np.array([self.bindings[i][1].center for i in ids])
        if not hasattr(self,'virgin_locations'):
            locations=np.array([cell.center for _,cell,_ in self.bindings])
            for k,indices in enumerate(self.region_cells):
                specs=self.model['regions'][k].get('plastic_support',[])
                for i,spec in zip(indices,specs):
                    if 'virgin_collocation_point' not in spec:continue
                    cell=self.bindings[i][1];point=np.asarray(spec['virgin_collocation_point'],float)
                    if point.shape!=(2,) or not np.isfinite(point).all() or np.max((point-cell.vertices[0])@cell.equations[:,:2].T+cell.equations[:,2])>=-1e-10*cell.scale:
                        raise ValueError('Virgin collocation point must lie strictly inside its support.')
                    locations[i]=point
            locations.setflags(write=False);self.virgin_locations=locations
        return self.virgin_locations[ids]

    def _support_cells(self,r,supports):
        mesh=r['mesh'];origin=mesh.vertices[0];local=mesh.vertices-origin
        hull=ConvexHull(local);tol=1e-10*mesh.scale
        if not all(mesh.planar):raise ValueError('P4 MC hosts must have planar faces.')
        for curve in mesh.curves:
            distances=(curve-origin)@hull.equations[:,:self.d].T+hull.equations[:,self.d]
            if np.min(np.max(abs(distances),axis=0))>tol:
                raise ValueError('P4 MC host must be convex; general sparse/adaptive containment is pending.')
        if abs(measure(mesh)-hull.volume)>1e-10*max(hull.volume,mesh.scale**self.d):raise ValueError('MC host boundary does not match its convex hull.')
        cells=[]
        for support in supports:
            if support.get('degree',0)!=0:raise ValueError('P4 constitutive coupling uses constant cell states; higher source degrees are available separately in P2.')
            cell=SupportCell(support['vertices'],r['name'])
            if cell.dimension!=self.d or np.max((cell.vertices-origin)@hull.equations[:,:self.d].T+hull.equations[:,self.d])>tol:
                raise ValueError('Plastic support crosses its host material boundary.')
            cells.append(cell)
        validate_supports(cells)
        if abs(sum(c.measure for c in cells)-hull.volume)>1e-10*max(hull.volume,mesh.scale**self.d):
            raise ValueError('P4 fixed cells must cover the whole MC region; sparse adaptive support is P6.')
        return cells

    def _groups(self):
        self.actions=BoundaryActions(self.regions,self.pairs,self.paired)
        self.groups=self.actions.groups;self.u0=self.actions.u0;self.t0=self.actions.t0

    def decode(self,z):return self.actions.decode(z)

    def apply(self,uu,tt):return self.actions.apply(uu,tt)

    def _point_strains(self,uu,tt,gravity=False):
        out=np.zeros((self.m,self.ke))
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:continue
            points=self._cell_points(ids)
            material=r['mat'] if gravity else replace(r['mat'],gamma=0.)
            _,stress,reports=fields(points,r['mesh'],material,uu[k],tt[k])
            if not all(p['converged'] for p in reports):raise NonlinearError('BOUNDARY_STRAIN_QUADRATURE','Uncertified fixed-cell boundary strain map.')
            strain=_elastic_strain(stress,material)
            out[ids]=np.array([vector(v)[self.eindices] for v in strain])
        return out.ravel()

    def _assemble(self):
        start=time.perf_counter();self.A=np.empty((self.n,self.n));self.L=np.empty((self.ne,self.n))
        self.gravity=[]
        for r in self.regions:self.gravity.append(boundary_rhs(r['mesh'],r['mat'])[0])
        self.b=(np.concatenate([g.ravel() for g in self.gravity])-self.apply(self.u0,self.t0))/self.length
        self.known_strain=self._point_strains(self.u0,self.t0,True)
        for j in range(self.n):
            z=np.zeros(self.n);z[j]=self.length;u,t=self.decode(z)
            self.A[:,j]=self.apply(u,t)/self.length;self.L[:,j]=self._point_strains(u,t)
        self._assemble_sources()
        self.assembly_seconds=time.perf_counter()-start

    def _assemble_sources(self):
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np))
        row_offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        for source,(k,cell,parameters) in enumerate(self.bindings):
            r=self.regions[k];ids=self.region_cells[k];points=self._cell_points(ids)
            rows=slice(row_offsets[k],row_offsets[k+1])
            for component,full_index in enumerate(self.pindices):
                P=tensor(np.eye(6)[full_index])*parameters.E
                poly=PolynomialStress(cell.center,{(0,)*self.d:P});column=source*self.kp+component
                values,_=source_displacement(r['mesh'].x,cell,poly,r['mat'])
                self.Q[rows,column]=values.ravel()/self.length
                result=source_fields(points,cell,poly,r['mat'])
                for a,i in enumerate(ids):
                    strain=np.zeros((3,3));strain[:self.d,:self.d]=result.strain[a]
                    self.R[i*self.ke:(i+1)*self.ke,column]=vector(strain)[self.eindices]

    def initial_state(self):return CoupledState(self.signature,np.zeros(self.n),tuple(PlasticState() for _ in self.bindings))

    def restore(self,data):
        if data.get('version')!=1 or data.get('signature')!=self.signature:raise ValueError('Restart geometry/material/BC signature mismatch.')
        state=CoupledState(self.signature,data['boundary_unknown'],tuple(PlasticState.from_dict(p) for p in data['plastic_states']),tuple(data['factors']))
        if state.fingerprint()!=data.get('fingerprint'):raise ValueError('Restart accepted-history checksum mismatch.')
        self._check_parent(state)
        if any(s.step!=len(state.factors) for s in state.plastic_states):raise ValueError('Restart load/material history counters disagree.')
        checks=self.certify(state)
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise ValueError('Restart does not represent a certified accepted equilibrium.')
        return state

    def _check_parent(self,parent):
        if parent.signature!=self.signature or parent.boundary_unknown.shape!=(self.n,) or len(parent.plastic_states)!=self.m:
            raise ValueError('Coupled history belongs to another model/support partition.')

    def plastic_vector(self,states):
        return np.concatenate([vector(p.elastic.stress(s.plastic_strain))[self.pindices]/p.E
                               for s,(_,cell,p) in zip(states,self.bindings)]) if self.m else np.empty(0)

    def _local(self,epsilon,parent,jacobian=False):
        values=[];trials=[];derivatives=[]
        for i,(_,cell,p) in enumerate(self.bindings):
            vector_e=epsilon[i*self.ke:(i+1)*self.ke]
            full=np.zeros(6);full[self.eindices]=vector_e;strain=tensor(full)
            trial=integrate(strain if self.d==3 else strain[:2,:2],p,parent.plastic_states[i],self.state)
            trials.append(trial);values.extend(vector(p.elastic.stress(trial.state.plastic_strain))[self.pindices]/p.E)
            if jacobian:
                C=np.column_stack([vector(p.elastic.stress(tensor(np.eye(6)[j]))) for j in range(6)])
                if self.state=='plane_stress' and p.c==0:
                    T=np.zeros((6,3));T[self.eindices,np.arange(3)]=1.;T[2]=[-1.,-1.,0.]
                    derivative=C@T
                else:
                    full_trial=trial if self.d==3 else integrate(trial.state.strain,p,parent.plastic_states[i])
                    D=full_trial.tangent
                    T=np.eye(6)[:,self.eindices]
                    if self.state=='plane_stress':
                        if abs(D[2,2])<p.E*1e-12:raise NonlinearError('SINGULAR_THICKNESS','Cannot condense plastic thickness derivative.')
                        T[2]=-D[2,self.eindices]/D[2,2]
                    derivative=(C-D)@T
                derivatives.append(derivative[self.pindices]/p.E)
        return np.asarray(values),tuple(trials),derivatives

    def _residual(self,w,factor,parent,jacobian=False):
        z=w[:self.n];p=w[self.n:];epsilon=self.L@z+self.R@p+factor*self.known_strain
        update,trials,derivatives=self._local(epsilon,parent,jacobian)
        residual=np.r_[self.A@z-self.Q@p-factor*self.b,p-update]
        if not jacobian:return residual,trials
        B=np.zeros((self.np,self.ne))
        for i,D in enumerate(derivatives):B[i*self.kp:(i+1)*self.kp,i*self.ke:(i+1)*self.ke]=D
        J=np.block([[self.A,-self.Q],[-B@self.L,np.eye(self.np)-B@self.R]])
        return residual,trials,J

    def trial(self,factor,parent):
        self._check_parent(parent)
        if not np.isfinite(factor) or factor<0:raise ValueError('Finite nonnegative load factor required.')
        before=parent.fingerprint();p0=self.plastic_vector(parent.plastic_states)
        try:initial=np.linalg.solve(self.A,factor*self.b+self.Q@p0)
        except np.linalg.LinAlgError as exc:raise NonlinearError('SINGULAR_ELASTIC_BLOCK','Elastic predictor is singular; accepted history unchanged.') from exc
        w=np.r_[initial,p0]
        history=[];start=time.perf_counter()
        for iteration in range(self.maxiter+1):
            try:residual,trials,J=self._residual(w,factor,parent,True)
            except ConstitutiveError as exc:raise NonlinearError(exc.code,str(exc),dict(iterations=iteration,parent_preserved=parent.fingerprint()==before)) from exc
            norm=float(np.max(abs(residual))) if len(residual) else 0.;history.append(norm)
            if norm<=self.tolerance:break
            if iteration==self.maxiter:raise NonlinearError('NONLINEAR_LIMIT','Coupled Newton limit; accepted history unchanged.',dict(residual_history=history,parent_preserved=parent.fingerprint()==before))
            try:step=np.linalg.solve(J,-residual)
            except np.linalg.LinAlgError as exc:raise NonlinearError('SINGULAR_JACOBIAN','Coupled tangent is singular; no collapse conclusion.',dict(residual_history=history)) from exc
            for cut in range(24):
                candidate=w+step*2.**(-cut)
                try:r,_=self._residual(candidate,factor,parent)
                except (ConstitutiveError,NonlinearError):continue
                if np.linalg.norm(r)<(1-1e-4*2.**(-cut))*np.linalg.norm(residual):w=candidate;break
            else:raise NonlinearError('LINE_SEARCH_UNRESOLVED','No certified residual-decreasing trial; no history committed.',dict(residual_history=history))
        candidate=CoupledState(self.signature,w[:self.n],tuple(t.state for t in trials),parent.factors+(float(factor),))
        try:checks=self.certify(candidate)
        except NonlinearError:raise
        except RuntimeError as exc:
            raise NonlinearError('PHYSICAL_QUADRATURE_UNMET',f'Final physical quadrature failed: {exc}; accepted history unchanged.',
                                 dict(residual_history=history,parent_preserved=parent.fingerprint()==before)) from exc
        if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
            raise NonlinearError('PHYSICAL_RESIDUAL_UNMET','Coupled iterate fails independent field/equilibrium checks.',checks)
        assert parent.fingerprint()==before
        report=dict(converged=True,factor=float(factor),iterations=iteration,residual_history=history,
                    seconds=time.perf_counter()-start,parent_preserved=True,**checks)
        return CoupledTrial(candidate,trials,before,report)

    def commit(self,parent,trial):
        self._check_parent(parent)
        if parent.fingerprint()!=trial.parent_fingerprint or not trial.report['converged']:raise ValueError('Stale or unconverged coupled trial.')
        for old,new in zip(parent.plastic_states,trial.local_trials):commit_trial(old,new)
        return trial.candidate

    def boundary_fields(self,state):
        uu,tt=self.decode(state.boundary_unknown*self.length)
        return [u+state.factor*v for u,v in zip(uu,self.u0)],[t+state.factor*v for t,v in zip(tt,self.t0)]

    def sources(self,state,k):
        result=[]
        for i in self.region_cells[k]:
            _,cell,p=self.bindings[i];P=p.elastic.stress(state.plastic_states[i].plastic_strain)
            result.append((cell,PolynomialStress(cell.center,{(0,)*self.d:P})))
        return result

    def _certify_source_displacement(self,points,cell,P,mat):return source_displacement(points,cell,P,mat)[0]

    def _certify_source_stress(self,points,cell,P,mat):return source_fields(points,cell,P,mat).stress

    def _certify_boundary_fields(self,points,mesh,mat,u,t):
        return fields(points,mesh,mat,u,t)

    def certify(self,state):
        uu,tt=self.boundary_fields(state);boundary=0.;constitutive=0.;local_residual=0.;total_force=np.zeros(self.d);force_scale=0.
        for accepted,(_,cell,p) in zip(state.plastic_states,self.bindings):
            scale=max(1.,p.c,np.linalg.norm(accepted.stress));principal=np.linalg.eigvalsh(accepted.stress)[::-1]
            local_residual=max(local_residual,float(np.linalg.norm(p.elastic.stress(accepted.strain-accepted.plastic_strain)-accepted.stress)/scale),
                               float(max(0.,np.max(p.yield_normals@principal-p.intercept))/scale))
            if self.state=='plane_stress':local_residual=max(local_residual,float(np.max(abs(accepted.stress[2]))/scale))
            if self.state=='plane_strain':local_residual=max(local_residual,float(abs(accepted.strain[2,2])))
        for k,r in enumerate(self.regions):
            mesh=r['mesh'];mat=replace(r['mat'],gamma=r['mat'].gamma*state.factor);sources=self.sources(state,k)
            source=np.zeros_like(mesh.x)
            for cell,P in sources:source+=self._certify_source_displacement(mesh.x,cell,P,mat)
            Hu=r['op'].apply(np.zeros_like(tt[k]),uu[k]);minusGt=r['op'].apply(-tt[k],np.zeros_like(uu[k]))
            left=Hu+minusGt;body=state.factor*self.gravity[k]
            scale=max(np.linalg.norm(Hu)+np.linalg.norm(minusGt)+np.linalg.norm(body)+np.linalg.norm(source),self.length*1e-12)
            boundary=max(boundary,float(np.linalg.norm(left-body-source)/scale))
            ids=self.region_cells[k]
            if ids:
                points=self._cell_points(ids)
                _,stress,reports=self._certify_boundary_fields(points,mesh,mat,uu[k],tt[k])
                if not all(p['converged'] for p in reports):raise NonlinearError('POINT_QUADRATURE_UNMET','Final boundary field was not certified.')
                for cell,P in sources:stress+=self._certify_source_stress(points,cell,P,mat)
                for local,i in enumerate(ids):
                    expected=state.plastic_states[i].stress;scale=max(1.,np.linalg.norm(expected),self.bindings[i][2].c)
                    constitutive=max(constitutive,float(np.linalg.norm(stress[local]-expected)/scale))
            s,w=mesh.regular_rule(32 if self.d==2 else 16);force=np.zeros(self.d)
            for e in range(mesh.ne):
                y,j,n=mesh.geometry(e,s);traction=mesh.shape(s)@tt[k][mesh.nfield*e:mesh.nfield*(e+1)]
                force+=(w*j)@traction;force_scale+=float((w*j)@np.linalg.norm(traction,axis=1))
            body_force=mat.body_force*measure(mesh);total_force+=force+body_force;force_scale+=np.linalg.norm(body_force)
        return dict(boundary_residual=boundary,constitutive_stress_residual=constitutive,local_state_residual=local_residual,
                    relative_force_imbalance=float(np.linalg.norm(total_force)/max(force_scale,1e-12)),
                    force_imbalance_kN=total_force.tolist())

    def export_regions(self,state):
        regions=[]
        for k,r in enumerate(self.regions):
            item=r.copy();item['mesh']=copy.copy(r['mesh']);sources=tuple(self.sources(state,k))
            item['mesh'].plastic_sources=sources;item['plastic_sources']=sources
            item['plastic_states']=tuple(state.plastic_states[i] for i in self.region_cells[k])
            item['coupled_history']=state;item['load_factor']=state.factor
            item['mat']=replace(r['mat'],gamma=r['mat'].gamma*state.factor);regions.append(item)
        return regions

    def solve_path(self,factors,parent=None):
        accepted=self.initial_state() if parent is None else parent;steps=[];failure=None
        self._check_parent(accepted)
        for factor in factors:
            before=accepted.fingerprint()
            try:trial=self.trial(factor,accepted)
            except NonlinearError as exc:
                assert accepted.fingerprint()==before
                failure=dict(code=exc.code,message=str(exc),requested_factor=float(factor),last_accepted_factor=accepted.factor,
                             accepted_history_preserved=True,detail=exc.report,classification='UNDETERMINED; not collapse')
                break
            accepted=self.commit(accepted,trial);steps.append(trial.report)
        u,t=self.boundary_fields(accepted)
        report=dict(dimension=self.d,converged=failure is None,error_code='OK' if failure is None else failure['code'],
                    backend='dense',coupling='monolithic boundary unknowns and cell eigenstress',
                    steps=steps,failure=failure,accepted_factors=list(accepted.factors),last_accepted_factor=accepted.factor,
                    assembly_seconds=self.assembly_seconds,fixed_cells=self.m,DOF=self.n,plastic_unknowns=self.np,
                    interface_field_nodes=len(self.pairs),
                    interface_displacement_jump_max=float(max([np.max(abs(u[a][i]-u[b][j])) for a,i,b,j in self.pairs] or [0.])),
                    interface_traction_imbalance_max=float(max([np.max(abs(t[a][i]+t[b][j])) for a,i,b,j in self.pairs] or [0.])),
                    true_relative_residual=max([s['boundary_residual'] for s in steps] or [0.]),
                    accuracy_scope='fixed-cell center collocation; off-center yielding/discretization needs spatial convergence')
        return self.export_regions(accepted),u,t,report


def solve_elastoplastic(model):
    factors=model.get('load_steps',[1.])
    if not isinstance(factors,(list,tuple)) or not factors or any(not np.isscalar(v) or not np.isfinite(v) or v<0 for v in factors):raise ValueError('Nonempty finite nonnegative load_steps required.')
    adaptive=model.get('adaptive_support')
    if adaptive is not None:
        if not isinstance(adaptive,dict) or not isinstance(adaptive.get('enabled',True),bool):raise ValueError('adaptive_support requires an object and boolean enabled flag.')
        if adaptive.get('enabled',True):
            from .adaptive_support import AdaptiveSolver
            return AdaptiveSolver(model).solve_path(factors)
    method=model.get('nonlinear',{}).get('method','monolithic')
    if method=='monolithic':problem=DenseElastoplasticProblem(model)
    elif method in ('reduced_lu','reduced_matrix_free'):
        from .elastic_elimination import ReducedElastoplasticProblem
        problem=ReducedElastoplasticProblem(model)
    elif method=='reduced_fmm':
        from .fmm_elastoplastic import FMMElastoplasticProblem
        problem=FMMElastoplasticProblem(model)
    else:raise ValueError('Unknown nonlinear method.')
    return problem.solve_path(factors)
