"""P6 transactional adaptive supports with full accepted-load replay.

All accepted snapshots survive remeshing. Temporary replay branches are never
published until field, yield-monitor and spatial-response checks succeed.
"""
import copy,hashlib,json,time
from dataclasses import dataclass,replace
from itertools import product
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.spatial import ConvexHull
from scipy.stats import qmc
from .adaptive_geometry import boundary_polygon,triangulate_polygon,bilinear,refine_cell
from .adaptive_problem import AdaptiveProblem,boundary_key
from .adaptive_boundary import align_boundary
from .analytic_sources2d import constant_source_fields
from .plastic_support import SupportCell
from .precision import fields,QuadraturePolicy,json_safe
from .constitutive_mc import PlasticState,integrate,ConstitutiveError
from .elastoplastic import CoupledState,NonlinearError,_elastic_strain


def canonical(value):return json.dumps(json_safe(value),sort_keys=True,separators=(',',':'),allow_nan=False)


@dataclass(frozen=True)
class AdaptiveConfig:
    enabled: bool=True
    max_levels: int=8
    max_cells: int=256
    monitor_order: int=2
    audit_samples: int=8
    response_samples: int=24
    yield_tolerance: float=.01
    response_tolerance: float=.01
    stress_tol: float=1e-4
    align_boundary: bool=True
    def __post_init__(self):
        if not isinstance(self.enabled,bool):raise ValueError('Adaptive enabled must be boolean.')
        if not isinstance(self.align_boundary,bool):raise ValueError('Adaptive align_boundary must be boolean.')
        for name,minimum in [('max_levels',0),('max_cells',1),('monitor_order',2),('audit_samples',4),('response_samples',8)]:
            value=getattr(self,name)
            if not isinstance(value,int) or isinstance(value,bool) or value<minimum:raise ValueError('Invalid adaptive '+name)
        if self.monitor_order>5:raise ValueError('Adaptive monitor order must be <=5.')
        if not np.isfinite([self.yield_tolerance,self.response_tolerance,self.stress_tol]).all() or not 0<self.yield_tolerance<=.01 or not 0<self.response_tolerance<=.01 or not 0<self.stress_tol<=1e-4:
            raise ValueError('Adaptive tolerances exceed the P6 gates.')


@dataclass(frozen=True)
class AdaptiveState:
    base_signature: str
    model_json: str
    frames: tuple
    work: tuple
    archives: tuple=()
    def __post_init__(self):
        object.__setattr__(self,'frames',tuple(self.frames));object.__setattr__(self,'work',tuple(float(w) for w in self.work));object.__setattr__(self,'archives',tuple(self.archives))
        if not self.frames or any(not isinstance(f,CoupledState) for f in self.frames) or len(self.work)!=len(self.frames) or not np.isfinite(self.work).all():
            raise ValueError('Finite work ledger and immutable coupled frames required.')
        if not isinstance(self.model_json,str) or not isinstance(json.loads(self.model_json),dict) or any(not isinstance(a,str) for a in self.archives):raise ValueError('Serialized immutable adaptive model/archive required.')
    @property
    def model(self):return json.loads(self.model_json)
    @property
    def current(self):return self.frames[-1]
    @property
    def factors(self):return self.current.factors
    def fingerprint(self):
        h=hashlib.sha256((self.base_signature+self.model_json).encode())
        for frame in self.frames:h.update(frame.fingerprint().encode())
        h.update(np.asarray(self.work,float).tobytes())
        for archive in self.archives:h.update(archive.encode())
        return h.hexdigest()
    def to_dict(self):
        return dict(version=1,base_signature=self.base_signature,model=self.model,frames=[f.to_dict() for f in self.frames],
                    work=list(self.work),archives=[json.loads(a) for a in self.archives],fingerprint=self.fingerprint())


@dataclass(frozen=True)
class AdaptiveTrial:
    candidate: AdaptiveState
    problem: object
    parent_fingerprint: str
    report: dict


def _sample_cell(cell,order=None,count=None):
    d=cell.dimension;v=cell.vertices
    if order is not None:
        z,_=leggauss(order);unit=(np.array(list(product(z,repeat=d)))+1)/2
    else:
        unit=qmc.Halton(d=d+2,scramble=False).random(count)[:,:d]
        unit=(unit+np.array([np.sqrt(j+2)%1 for j in range(d)]))%1
        unit=.03+.94*unit
        if d==2 and len(v)==4:
            # Independent corner-layer audits with a complete D4 orbit avoid
            # introducing a preferred refinement direction in symmetric data.
            base=.03+.04*unit[:max(1,(count+7)//8)]
            unit=np.array([q for p in base for q in [(p[0],p[1]),(1-p[0],p[1]),(p[0],1-p[1]),(1-p[0],1-p[1]),
                                                        (p[1],p[0]),(1-p[1],p[0]),(p[1],1-p[0]),(1-p[1],1-p[0])]])
    if d==2:
        if len(v)==4:return np.array([bilinear(v,2*s-1,2*t-1) for s,t in unit])
        s=unit[:,0];t=unit[:,1];return v[0]+s[:,None]*(v[1]-v[0])+(1-s[:,None])*t[:,None]*(v[2]-v[0])
    if len(v)==4:
        # Positive barycentric coordinates; no source-face sample.
        extra=(unit.sum(axis=1)*.6180339887498949)%1;weights=-np.log(np.c_[unit, .03+.94*extra])
        weights/=weights.sum(axis=1)[:,None];return weights@v
    lower=v.min(axis=0);upper=v.max(axis=0)
    if all(np.min(abs(v[:,j,None]-[lower[j],upper[j]]),axis=1).max()<1e-12*cell.scale for j in range(3)):
        return lower+unit*(upper-lower)
    # General convex hull: radial interior samples in face tetrahedra.
    faces=cell.mesh.elements;result=[]
    for i,u in enumerate(unit):
        face=v[faces[i%len(faces)]];s,t=u[:2];p=face[0]+s*(face[1]-face[0])+(1-s)*t*(face[2]-face[0])
        result.append(cell.center+(.1+.8*u[2])*(p-cell.center))
    return np.array(result)


def prepare_model(model):
    concrete=copy.deepcopy(model);concrete.pop('adaptive_support',None)
    controls=concrete.setdefault('nonlinear',{});controls.setdefault('method','reduced_lu')
    if controls['method'] not in ('reduced_lu','reduced_matrix_free'):raise ValueError('Adaptive support requires a P5 reduced method.')
    from .model import build
    elastic=copy.deepcopy(concrete);elastic.setdefault('solver',{})['backend']='dense'
    for spec in elastic['regions']:spec['material']['model']='elastic'
    regions,_,_=build(elastic)
    for k,(spec,r) in enumerate(zip(concrete['regions'],regions)):
        if spec['material'].get('model','elastic')!='mohr_coulomb':continue
        supports=spec.get('plastic_support')
        if not supports:
            if model['dimension']==2:
                polygon=boundary_polygon(r['mesh'])
                try:cells=[SupportCell(polygon,spec['name'])]
                except ValueError:cells=[SupportCell(t,spec['name']) for t in triangulate_polygon(polygon)]
            else:
                mesh=r['mesh'];local=mesh.vertices-mesh.vertices[0];hull=ConvexHull(local);corners=mesh.vertices[hull.vertices]
                if len(corners) in (4,8):cells=[SupportCell(corners,spec['name'])]
                else:
                    center=mesh.vertices[0]+local[hull.vertices].mean(axis=0)
                    cells=[SupportCell(np.vstack([center,mesh.vertices[t]]),spec['name']) for t in hull.simplices]
            supports=[dict(vertices=c.vertices.tolist()) for c in cells];spec['plastic_support']=supports
        for j,support in enumerate(supports):
            support.setdefault('id',f'{spec["name"]}:{j}');support.setdefault('level',0)
            if not isinstance(support['id'],str) or not support['id'] or not isinstance(support['level'],int) or isinstance(support['level'],bool) or support['level']<0:
                raise ValueError('Adaptive support requires a nonempty ID and nonnegative integer level.')
    ids=[s['id'] for r in concrete['regions'] for s in r.get('plastic_support',[])]
    if len(set(ids))!=len(ids):raise ValueError('Adaptive point IDs must be unique.')
    return concrete


class AdaptiveSolver:
    def __init__(self,model,progress=None):
        config=model.get('adaptive_support',{})
        if not isinstance(config,dict):raise ValueError('adaptive_support must be an object.')
        if progress is not None and not callable(progress):raise ValueError('Adaptive progress hook must be callable.')
        self.progress=progress;self.config=AdaptiveConfig(**config);self.original=copy.deepcopy(model)
        if not self.config.enabled:raise ValueError('AdaptiveSolver requires adaptive support enabled.')
        identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
        self.signature=hashlib.sha256(canonical(identity).encode()).hexdigest()
        concrete=prepare_model(model);self.problem=AdaptiveProblem(concrete);self.bundle=self.problem.boundary_bundle
        self.initial=AdaptiveState(self.signature,canonical(concrete),(self.problem.initial_state(),),(0.,))
        self.probes={}
        for k,r in enumerate(self.problem.regions):
            if not self.problem.region_cells[k]:continue
            local=r['mesh'].recentered();lower=local.vertices.min(axis=0);width=np.ptp(local.vertices,axis=0)
            unit=qmc.Halton(d=self.problem.d,scramble=False).random(self.config.response_samples*100)
            unit=(unit+np.array([np.sqrt(j+2)%1 for j in range(self.problem.d)]))%1;unit=.02+.96*unit
            points=[p for p in lower+unit*width if local.inside(p)]
            if len(points)<self.config.response_samples:raise ValueError('Cannot place independent response probes.')
            self.probes[k]=np.array(points[:self.config.response_samples])+r['mesh'].vertices[0]
        self.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=self.config.stress_tol,max_points=1000000)

    def initial_state(self):return self.initial

    def _progress(self,**data):
        if self.progress is not None:self.progress(copy.deepcopy(json_safe(data)))

    def _context(self,state):
        if not isinstance(state,AdaptiveState):raise ValueError('AdaptiveState required.')
        if state.base_signature!=self.signature:raise ValueError('Adaptive state belongs to another model/configuration.')
        if self.problem.signature==state.current.signature:return self.problem
        bundle=self.bundle if boundary_key(state.model)==self.bundle.signature else None
        return AdaptiveProblem(state.model,bundle)

    def _work_increment(self,problem,old,new):
        return sum(cell.measure*float(np.sum(b.stress*(b.plastic_strain-a.plastic_strain))) for a,b,(_,cell,p) in zip(old.plastic_states,new.plastic_states,problem.bindings))

    def _replay(self,model,factors,bundle):
        key=json.dumps(model,sort_keys=True,separators=(',',':'),allow_nan=False);factors=tuple(factors);cached=getattr(self,'_replay_cache',None)
        if cached is not None and cached[0]==key and np.asarray(factors[:len(cached[2][-1].factors)],float).tobytes()==np.asarray(cached[2][-1].factors,float).tobytes():
            _,problem,saved_frames,saved_work,saved_steps=cached
            frames=list(saved_frames);work=list(saved_work);steps=copy.deepcopy(saved_steps)
            self._progress(stage='reusing_replay_prefix',cells=problem.m,factors=list(frames[-1].factors))
        else:
            # Retain at most one private verification grid, and release it
            # before constructing a different model or a different load path.
            self._replay_cache=None;cached=None
            bundle=bundle if boundary_key(model)==bundle.signature else None
            try:problem=AdaptiveProblem(model,bundle)
            except ValueError as exc:raise NonlinearError('ADAPTIVE_REPLAY_GEOMETRY_UNMET',f'Candidate adaptive model could not be built: {exc}; accepted history unchanged.') from exc
            frames=[problem.initial_state()];work=[0.];steps=[]
        for factor in factors[len(frames)-1:]:
            self._progress(stage='replaying',cells=problem.m,factor=float(factor))
            trial=problem.trial(factor,frames[-1]);state=problem.commit(frames[-1],trial)
            work.append(work[-1]+self._work_increment(problem,frames[-1],state));frames.append(state);steps.append(trial.report)
        self._replay_cache=(key,problem,tuple(frames),tuple(work),copy.deepcopy(steps))
        return problem,tuple(frames),tuple(work),steps

    def _fields(self,problem,state,points):
        regions=problem.export_regions(state);u,t=problem.boundary_fields(state);values={}
        for k,query in points.items():
            r=regions[k]
            if problem.d==2:uv,sv,reports=self._constant_fields2d(query,r,u[k],t[k])
            else:uv,sv,reports=fields(query,r['mesh'],r['mat'],u[k],t[k],self.policy)
            if not all(c['converged'] for c in reports):raise NonlinearError('ADAPTIVE_QUADRATURE_UNMET','An adaptive field/probe was not certified.')
            values[k]=(uv,sv,reports)
        return values

    def _constant_fields2d(self,query,region,u,t):
        mesh=copy.copy(region['mesh']);sources=tuple(mesh.plastic_sources);mesh.plastic_sources=()
        policy=replace(self.policy,displacement_tol=self.policy.displacement_tol/2,stress_tol=self.policy.stress_tol/2) if sources else self.policy
        uv,sv,reports=fields(query,mesh,region['mat'],u,t,policy)
        for cell,P in sources:
            try:value=constant_source_fields(query,cell,P,region['mat'])
            except ValueError as exc:raise NonlinearError('ADAPTIVE_SOURCE_FACE_AMBIGUITY',str(exc)) from exc
            uv+=value.displacement;sv+=value.stress
            for report,source_report in zip(reports,value.reports):
                if not report['value_available']:continue
                error=np.asarray(report['error_estimate'],float)
                error[:2]+=source_report['displacement_roundoff_estimate_m'];error[2:]+=source_report['stress_roundoff_estimate_kPa']
                report['error_estimate']=error.tolist()
                report['analytic_constant_sources']=report.get('analytic_constant_sources',0)+1
        if sources:
            target=np.r_[np.full(2,self.policy.displacement_tol),np.full(5,self.policy.stress_tol)]
            for report in reports:
                report['tolerance']=target.tolist()
                if report['value_available']:
                    report['converged']=report['converged'] and bool(np.all(np.asarray(report['error_estimate'])<=target))
                    if not report['converged']:report['error_code']='ADAPTIVE_FIELD_TOLERANCE_UNMET'
                    report['error_scope']+='; exact constant 2D source primitives with floating point error estimate; support discretization excluded'
        return uv,sv,reports

    def _monitor(self,problem,frames):
        # Repeated checks of precisely the same immutable path must use the
        # same certified fields. Keep only one complete monitor result per
        # private problem; never reuse it for a new load or sampling policy.
        cache_key=(problem.signature,tuple(f.fingerprint() for f in frames),
                   canonical(vars(self.config)),canonical(vars(self.policy)))
        cached=getattr(problem,'_adaptive_monitor_cache',None)
        if cached is not None and cached[0]==cache_key:return cached[1].copy(),copy.deepcopy(cached[2])
        points={};owners={};training={}
        for k,r in enumerate(problem.regions):
            ids=problem.region_cells[k]
            if not ids:continue
            query=[];owner=[];train=[]
            for i in ids:
                cell=problem.bindings[i][1];a=_sample_cell(cell,order=self.config.monitor_order);b=_sample_cell(cell,count=self.config.audit_samples)
                query.extend(np.vstack([a,b]));owner.extend([i]*(len(a)+len(b)));train.extend([True]*len(a)+[False]*len(b))
            points[k]=np.array(query);owners[k]=owner;training[k]=train
        indicator=np.zeros(problem.m);coarse=0.;audit=0.;uniform=True;failed=[];yield_max=0.;consistency_max=0.;axis_scores=np.zeros((problem.m,problem.d))
        histories={k:[PlasticState() for _ in query] for k,query in points.items()};invalid={k:set() for k in points}
        sampling_key=(problem.signature,canonical(vars(self.config)),canonical(vars(self.policy)))
        field_cache=getattr(problem,'_adaptive_monitor_frame_cache',None)
        if field_cache is None or field_cache[0]!=sampling_key:
            field_cache=(sampling_key,{});problem._adaptive_monitor_frame_cache=field_cache
        saved_fields=field_cache[1];point_count=sum(len(p) for p in points.values())
        # Off-center constitutive consistency is stronger than yield alone:
        # an inadmissibly extended plastic support may have f<0 everywhere.
        # Replay each monitor's strain path from accepted global snapshots.
        for frame in frames[1:]:
            fingerprint=frame.fingerprint()
            if fingerprint in saved_fields:values=saved_fields[fingerprint]
            else:
                values=self._fields(problem,frame,points)
                # Keep only numeric fields and the error estimates used below,
                # not the large per-element quadrature diagnostics. Old frames
                # are immutable; material histories are still replayed below.
                if len(saved_fields)<16 and point_count*(len(saved_fields)+1)<=100000:
                    compact={}
                    for k,(uv,sv,reports) in values.items():
                        a=uv.copy();b=sv.copy();a.setflags(write=False);b.setflags(write=False)
                        compact[k]=(a,b,tuple(dict(error_estimate=list(r['error_estimate'])) for r in reports))
                    saved_fields[fingerprint]=compact
            for k,(uv,stress,reports) in values.items():
                for i in problem.region_cells[k]:
                    local=np.array([s for s,owner in zip(stress,owners[k]) if owner==i]);scale=max(1.,problem.bindings[i][2].c,np.linalg.norm(local.mean(axis=0)))
                    if np.max(np.linalg.norm(local-local.mean(axis=0),axis=(1,2)))/scale>1e-5:uniform=False
                    cell=problem.bindings[i][1];positions=np.array([p for p,owner in zip(points[k],owners[k]) if owner==i])
                    g=np.linalg.lstsq((positions-cell.center)/cell.scale,(local-local.mean(axis=0)).reshape(len(local),9),rcond=None)[0]
                    if problem.d==2 and len(cell.vertices)==4:
                        v=cell.vertices;directions=np.array([(v[1]-v[0]+v[2]-v[3])/2,(v[3]-v[0]+v[2]-v[1])/2])/cell.scale
                    else:directions=np.diag(np.ptp(cell.vertices,axis=0)/cell.scale)
                    axis_scores[i]=np.maximum(axis_scores[i],np.linalg.norm(directions@g,axis=1)/scale)
                for number,(s,report,i,is_training) in enumerate(zip(stress,reports,owners[k],training[k])):
                    p=problem.bindings[i][2];principal=np.linalg.eigvalsh(s)[::-1];scale=max(1.,p.c,np.linalg.norm(s))
                    residual=max(0.,float(max(p.yield_normals@principal-p.intercept)))
                    eigenstress=p.elastic.stress(frame.plastic_states[i].plastic_strain)
                    epsilon=_elastic_strain(s+eigenstress,p.elastic)
                    consistency=float('inf')
                    if number not in invalid[k]:
                        try:
                            trial=integrate(epsilon if problem.d==3 else epsilon[:2,:2],p,histories[k][number],problem.state)
                            consistency=float(np.linalg.norm(trial.state.stress-s));histories[k][number]=trial.state
                        except ConstitutiveError as exc:
                            invalid[k].add(number);failed.append(dict(frame=frame.step if hasattr(frame,'step') else len(frame.factors),cell=i,point=points[k][number].tolist(),code=exc.code))
                    uncertainty=max(np.linalg.norm(n) for n in p.yield_normals)*np.linalg.norm(report['error_estimate'][problem.d:])
                    error=(max(residual,consistency)+uncertainty)/scale;indicator[i]=max(indicator[i],error)
                    yield_max=max(yield_max,(residual+uncertainty)/scale);consistency_max=max(consistency_max,(consistency+uncertainty)/scale)
                    if is_training:coarse=max(coarse,error)
                    else:audit=max(audit,error)
        report=dict(maximum_training_yield_indicator=coarse,maximum_independent_yield_indicator=audit,
                              maximum_yield_violation=yield_max,maximum_constitutive_path_residual=consistency_max,
                              evaluated_points=sum(len(p) for p in points.values()),replayed_monitor_steps=len(frames)-1,failed_material_returns=failed,
                              uniform_stress_within_quadrature=uniform,includes_constitutive_path_residual=True,
                              axis_scores=axis_scores.tolist(),
                              scope='finite interior yield/constitutive-path samples plus quadrature uncertainty; no rigorous continuum upper bound')
        problem._adaptive_monitor_cache=(cache_key,indicator.copy(),copy.deepcopy(report))
        return indicator,report

    def _response(self,problem,state,work):
        values=self._fields(problem,state,self.probes);u,t=problem.boundary_fields(state);boundary_work=0.
        for r,uv,tv in zip(problem.regions,u,t):
            mesh=r['mesh'];s,w=mesh.regular_rule(16)
            for e in range(mesh.ne):
                N=mesh.shape(s);sl=slice(e*mesh.nfield,(e+1)*mesh.nfield)
                boundary_work+=float((w*mesh.geometry(e,s)[1])@np.sum((N@uv[sl])*(N@tv[sl]),axis=1))
        return dict(u=np.concatenate([v[0].ravel() for v in values.values()]),stress=np.concatenate([v[1].ravel() for v in values.values()]),
                    work=float(work),boundary_work=boundary_work)

    def _difference(self,a,b):
        return {name:float(np.linalg.norm(np.asarray(a[name])-b[name])/max(np.linalg.norm(b[name]),floor)) for name,floor in [('u',1e-12),('stress',1.),('work',1e-10),('boundary_work',1e-10)]}

    def _refined_model(self,problem,ids,uniform_verification=False,axis_scores=None):
        model=copy.deepcopy(problem.model);selected=set(ids);record=[];total=problem.m
        for k,spec in enumerate(model['regions']):
            if not problem.region_cells[k]:continue
            supports=[]
            for j,i in enumerate(problem.region_cells[k]):
                old=spec['plastic_support'][j]
                if i not in selected:supports.append(old);continue
                if old.get('level',0)>=self.config.max_levels:raise NonlinearError('ADAPTIVE_LIMIT','Maximum support refinement level reached.')
                cell=problem.bindings[i][1]
                # Longest-direction trisection grades the grid without an
                # unnecessary factor-nine expansion of every flagged quad.
                axis=None
                if cell.dimension==2 and len(cell.vertices)==4:
                    v=cell.vertices;lengths=[np.linalg.norm(v[1]-v[0])+np.linalg.norm(v[2]-v[3]),np.linalg.norm(v[3]-v[0])+np.linalg.norm(v[2]-v[1])]
                    axis=int(np.argmax(lengths))
                if cell.dimension==3:
                    lower=cell.vertices.min(axis=0);upper=cell.vertices.max(axis=0)
                    if len(cell.vertices)==8 and all(np.min(abs(cell.vertices[:,a,None]-[lower[a],upper[a]]),axis=1).max()<1e-12*cell.scale for a in range(3)):
                        axis=int(np.argmax(upper-lower))
                if axis is not None and axis_scores is not None and max(axis_scores[i])>1e-5:axis=int(np.argmax(axis_scores[i]))
                try:children=refine_cell(cell,axis)
                except ValueError as exc:raise NonlinearError('ADAPTIVE_GEOMETRY_UNMET',f'Adaptive support subdivision failed: {exc}; accepted history unchanged.') from exc
                total+=len(children)-1
                if total>self.config.max_cells:raise NonlinearError('ADAPTIVE_LIMIT','Maximum support count reached.')
                point=problem._cell_points([i])[0];central=int(np.argmin([np.linalg.norm(c.center-point) for c in children]));level=old.get('level',0)+1
                for number,child in enumerate(children):
                    item=dict(vertices=child.vertices.tolist(),id=old['id'] if number==central else f'{old["id"]}/s{level}c{number}',level=level)
                    if number==central:item['history_point']=point.tolist()
                    supports.append(item)
                record.append(dict(point_id=old['id'],axis=axis,children=len(children),retained_child=central))
            spec['plastic_support']=supports
        all_ids=[s['id'] for r in model['regions'] for s in r.get('plastic_support',[])]
        if len(all_ids)!=len(set(all_ids)):raise NonlinearError('ADAPTIVE_POINT_ID_COLLISION','Refined material-point IDs collide; history unchanged.')
        if self.config.align_boundary:
            try:model,boundary_changed=align_boundary(model)
            except ValueError as exc:raise NonlinearError('ADAPTIVE_GEOMETRY_UNMET',f'Adaptive boundary subdivision failed: {exc}; accepted history unchanged.') from exc
        else:boundary_changed=False
        record.append(dict(boundary_mesh_refined=boundary_changed))
        return model,record

    def trial(self,factor,parent):
        if not np.isscalar(factor) or not np.isfinite(factor) or factor<0:raise ValueError('Finite nonnegative adaptive load factor required.')
        before=parent.fingerprint();problem=self._context(parent);fixed=problem.trial(factor,parent.current)
        frames=parent.frames+(fixed.candidate,);work=parent.work+(parent.work[-1]+self._work_increment(problem,parent.current,fixed.candidate),)
        original_model=parent.model_json;records=[];response=None;changed=False
        for iteration in range(self.config.max_cells):
            self._progress(stage='monitoring',iteration=iteration,cells=problem.m,factor=float(factor))
            state=frames[-1];indicator,monitor=self._monitor(problem,frames)
            active=[i for i,s in enumerate(state.plastic_states) if s.equivalent_plastic_strain>1e-14 or np.linalg.norm(s.plastic_strain)>1e-14]
            bad=np.flatnonzero(indicator>self.config.yield_tolerance).tolist()
            if not bad and not active:break
            current_response=self._response(problem,state,work[-1]) if response is None else response
            selected=bad or active;model,refinement=self._refined_model(problem,selected,not bad and monitor['uniform_stress_within_quadrature'],monitor['axis_scores'])
            self._progress(stage='refining',iteration=iteration,cells=problem.m,selected=len(selected),monitor=monitor,
                           target_cells=sum(len(r.get('plastic_support',[])) for r in model['regions']))
            fine,new_frames,new_work,replay_steps=self._replay(model,state.factors,problem.boundary_bundle)
            fine_indicator,fine_monitor=self._monitor(fine,new_frames);fine_response=self._response(fine,new_frames[-1],new_work[-1])
            difference=self._difference(current_response,fine_response)
            self._progress(stage='checked',iteration=iteration,cells=fine.m,monitor=fine_monitor,response_difference=difference)
            records.append(dict(iteration=iteration,cells=problem.m,refined_cells=fine.m,refinement=refinement,
                                monitor=monitor,refined_monitor=fine_monitor,response_difference=difference,replayed_factors=list(state.factors)))
            if max(difference.values())<=self.config.response_tolerance and max(fine_indicator,default=0.)<=self.config.yield_tolerance:
                if not bad:break  # Verified coarse grid remains the published grid.
                problem,frames,work=fine,new_frames,new_work;changed=True;response=fine_response;break
            problem,frames,work=fine,new_frames,new_work;changed=True;response=fine_response
        else:raise NonlinearError('ADAPTIVE_LIMIT','Adaptive support loop did not meet spatial gates.')
        # Re-evaluate the published candidate after the last branch decision.
        indicator,monitor=self._monitor(problem,frames)
        if max(indicator,default=0.)>self.config.yield_tolerance:raise NonlinearError('ADAPTIVE_YIELD_UNMET','Published support grid fails the independent yield monitor.',monitor)
        archives=parent.archives
        if canonical(problem.model)!=original_model:
            archives=archives+(canonical(dict(model=parent.model,frames=[f.to_dict() for f in parent.frames],work=list(parent.work))),)
        candidate=AdaptiveState(self.signature,canonical(problem.model),frames,work,archives)
        assert parent.fingerprint()==before
        report=dict(converged=True,factor=float(factor),fixed_cells=problem.m,spatial_iterations=records,
                    monitor=monitor,parent_preserved=True,history_method='full load-path replay; previous accepted snapshots retained',
                    accepted_history_replayed=list(parent.factors) if changed else [],plastic_work_estimate=work[-1],
                    current_physical_checks=problem.certify(candidate.current))
        return AdaptiveTrial(candidate,problem,before,report)

    def commit(self,parent,trial):
        if parent.fingerprint()!=trial.parent_fingerprint or not trial.report['converged']:raise ValueError('Stale or failed adaptive trial.')
        if trial.candidate.base_signature!=self.signature or trial.problem.signature!=trial.candidate.current.signature:raise ValueError('Adaptive trial context mismatch.')
        self.problem=trial.problem;self.bundle=trial.problem.boundary_bundle;return trial.candidate

    def restore(self,data):
        if data.get('version')!=1 or data.get('base_signature')!=self.signature:raise ValueError('Adaptive checkpoint model/configuration mismatch.')
        model=data['model'];bundle=self.bundle if boundary_key(model)==self.bundle.signature else None;problem=AdaptiveProblem(model,bundle);frames=[]
        for raw in data['frames']:
            frame=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']))
            if frame.fingerprint()!=raw['fingerprint'] or frame.signature!=problem.signature:raise ValueError('Adaptive frame checksum mismatch.')
            frames.append(frame)
        state=AdaptiveState(self.signature,canonical(model),tuple(frames),tuple(data['work']),tuple(canonical(a) for a in data['archives']))
        if state.fingerprint()!=data.get('fingerprint') or len(frames)!=len(state.factors)+1 or len(state.work)!=len(frames):raise ValueError('Adaptive history checksum/length mismatch.')
        for j,frame in enumerate(frames):
            if len(frame.factors)!=j or frame.factors!=state.factors[:j] or any(s.step!=j for s in frame.plastic_states):raise ValueError('Adaptive history counters disagree.')
        problem.restore(frames[-1].to_dict());self.problem=problem;self.bundle=problem.boundary_bundle;return state

    def solve_path(self,factors,parent=None):
        accepted=self.initial_state() if parent is None else parent;steps=[];failure=None;start=time.perf_counter()
        for factor in factors:
            before=accepted.fingerprint()
            try:trial=self.trial(factor,accepted)
            except (NonlinearError,RuntimeError,MemoryError) as exc:
                assert accepted.fingerprint()==before
                failure=dict(code=getattr(exc,'code','ADAPTIVE_QUADRATURE_OR_MEMORY_UNMET'),message=str(exc),requested_factor=float(factor),
                             last_accepted_factor=accepted.current.factor,accepted_history_preserved=True,classification='UNDETERMINED; not collapse',detail=getattr(exc,'report',{}));break
            accepted=self.commit(accepted,trial);steps.append(trial.report)
        problem=self._context(accepted);regions=problem.export_regions(accepted.current);u,t=problem.boundary_fields(accepted.current)
        for k,r in enumerate(regions):
            r['adaptive_history']=accepted;r['adaptive_points']=problem._cell_points(problem.region_cells[k])
            r['adaptive_point_ids']=[s['id'] for s in accepted.model['regions'][k].get('plastic_support',[])]
        report=dict(converged=failure is None,error_code='OK' if failure is None else failure['code'],coupling='adaptive full-path replay',backend='dense',
                    accepted_factors=list(accepted.factors),last_accepted_factor=accepted.current.factor,steps=steps,failure=failure,
                    fixed_cells=problem.m,DOF=problem.n,plastic_unknowns=problem.np,seconds=time.perf_counter()-start,
                    true_relative_residual=max([s['current_physical_checks']['boundary_residual'] for s in steps] or [0.]),
                    accuracy_scope='finite independent yield samples and mesh-response estimates; continuum upper bound not proved')
        return regions,u,t,report
