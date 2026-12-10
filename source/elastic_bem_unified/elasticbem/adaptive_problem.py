"""P6 fixed-partition problem with reusable elastic block and dense cell maps."""
import copy,hashlib,json,time,warnings
from dataclasses import dataclass
import numpy as np
from scipy.linalg import lu_factor,LinAlgWarning
from .adaptive_geometry import boundary_polygon,validate_polygon_partition
from .plastic_support import SupportCell
from .plastic_matrices import constant_source_matrices
from .interior_maps import BoundaryStrainMap
from .elastic_elimination import ReducedElastoplasticProblem
from .elastoplastic import NonlinearError
from .gravity import boundary_rhs
from .analytic_sources2d import gravity_boundary,constant_source_displacement,constant_source_fields
from .plastic_integrals import source_displacement,source_fields


def boundary_key(model):
    fixed=copy.deepcopy(model)
    for key in ['load_steps','nonlinear','adaptive_support']:fixed.pop(key,None)
    for region in fixed['regions']:
        region.pop('plastic_support',None);region['material']['model']='elastic'
    return hashlib.sha256(json.dumps(fixed,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


@dataclass(frozen=True)
class BoundaryBundle:
    signature: str
    method: str
    regions: tuple
    pairs: tuple
    paired: frozenset
    gravity: tuple
    b: np.ndarray
    A: object
    lu: object
    zb: object


class AdaptiveProblem(ReducedElastoplasticProblem):
    def __init__(self,model,boundary_bundle=None):
        if boundary_bundle is not None and not isinstance(boundary_bundle,BoundaryBundle):raise ValueError('Invalid elastic bundle.')
        self.boundary_bundle=boundary_bundle;self._strain_maps={};self.source_reports=[]
        super().__init__(model)

    def _build_boundary(self,model):
        self._boundary_signature=boundary_key(model)
        if self.boundary_bundle is None:return super()._build_boundary(model)
        bundle=self.boundary_bundle
        if bundle.signature!=self._boundary_signature or bundle.method!=self.method:
            raise ValueError('Boundary geometry/material/load/BC or method changed; elastic bundle invalid.')
        return [r.copy() for r in bundle.regions],list(bundle.pairs),set(bundle.paired)

    def _support_cells(self,r,supports):
        if self.d==3:return super()._support_cells(r,supports)
        cells=[]
        for support in supports:
            if support.get('degree',0)!=0:raise ValueError('Adaptive constitutive cells use degree zero.')
            cells.append(SupportCell(support['vertices'],r['name']))
        validate_polygon_partition(boundary_polygon(r['mesh']),cells)
        return cells

    def _cell_points(self,ids):
        if self.relocated:return super()._cell_points(ids)
        if not hasattr(self,'point_locations'):
            locations=[]
            for i,(k,cell,parameters) in enumerate(self.bindings):
                local=self.region_cells[k].index(i);spec=self.model['regions'][k]['plastic_support'][local]
                point=np.asarray(spec.get('history_point',cell.center),float)
                if point.shape!=(self.d,) or not np.isfinite(point).all() or np.linalg.norm(point-cell.center)>max(1e-10*cell.scale,8*np.finfo(float).eps*np.max(abs(cell.vertices))):
                    raise ValueError('Retained history point must match the cell centroid to coordinate precision.')
                if np.max((point-cell.vertices[0])@cell.equations[:,:self.d].T+cell.equations[:,self.d])>=-1e-10*cell.scale:
                    raise ValueError('History point must remain strictly inside its child support.')
                locations.append(point.copy())
            self.point_locations=np.array(locations)
        return self.point_locations[ids]

    def _point_strains(self,uu,tt,gravity=False):
        out=np.zeros((self.m,self.ke))
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:continue
            if k not in self._strain_maps:
                scale=max([s for kind,nodes,c,s in self.groups if any(a==k for a,i in nodes)] or [r['mat'].E/r['mesh'].scale])
                self._strain_maps[k]=BoundaryStrainMap(self._cell_points(ids),r['mesh'],r['mat'],self.length,scale*self.length)
            out[ids]=self._strain_maps[k].apply(uu[k],tt[k],gravity).reshape(len(ids),self.ke)
        return out.ravel()

    def sources(self,state,k):
        # An exactly zero potential contributes neither displacement nor stress.
        # Keep its material state/point in the ledger, but avoid quadrature of
        # identically zero sources during physical certification and export.
        return [(cell,P) for cell,P in super().sources(state,k)
                if any(np.any(value) for value in P.effective(self.regions[k]['mat']).coefficients.values())]

    def certify(self,state):
        if self.d!=2:return super().certify(state)
        self._independent_source_checks=[];self._full_source_fallbacks=0;checks=super().certify(state)
        checks['source_evaluation']='exact constant 2D primitives with P2 fallback; fresh all-point residual plus independent P2 samples'
        checks['P2_full_source_fallbacks']=self._full_source_fallbacks
        checks['independent_P2_sample_checks']=sum(c['points'] for c in self._independent_source_checks)
        checks['maximum_independent_displacement_difference_m']=max([c.get('u',0.) for c in self._independent_source_checks] or [0.])
        checks['maximum_independent_stress_difference_kPa']=max([c.get('stress',0.) for c in self._independent_source_checks] or [0.])
        return checks

    def _source_samples(self,points,cell):
        return np.unique([0,len(points)-1,int(np.argmin(np.linalg.norm(points-cell.center,axis=1)))])

    def _certify_source_displacement(self,points,cell,P,mat):
        if self.d!=2:return super()._certify_source_displacement(points,cell,P,mat)
        value,error=constant_source_displacement(points,cell,P,mat)
        if not np.all(error<=1e-13+1e-10*np.linalg.norm(value,axis=1)):
            self._full_source_fallbacks+=1;return super()._certify_source_displacement(points,cell,P,mat)
        ids=self._source_samples(points,cell);reference,_=source_displacement(points[ids],cell,P,mat)
        difference=np.linalg.norm(value[ids]-reference,axis=1)
        if not np.all(difference<=1e-13+1e-10*np.linalg.norm(reference,axis=1)+error[ids]):raise NonlinearError('INDEPENDENT_SOURCE_UNMET','Analytic/P2 displacement comparison failed.')
        self._independent_source_checks.append(dict(points=len(ids),u=float(max(difference))))
        return value

    def _certify_source_stress(self,points,cell,P,mat):
        if self.d!=2:return super()._certify_source_stress(points,cell,P,mat)
        value=constant_source_fields(points,cell,P,mat);error=np.array([r['stress_roundoff_estimate_kPa'] for r in value.reports])
        if not np.all(error<=1e-8+1e-10*np.linalg.norm(value.stress,axis=(1,2))):
            self._full_source_fallbacks+=1;return super()._certify_source_stress(points,cell,P,mat)
        ids=self._source_samples(points,cell);reference=source_fields(points[ids],cell,P,mat).stress
        difference=np.linalg.norm(value.stress[ids]-reference,axis=(1,2))
        if not np.all(difference<=1e-8+1e-10*np.linalg.norm(reference,axis=(1,2))+error[ids]):raise NonlinearError('INDEPENDENT_SOURCE_UNMET','Analytic/P2 stress comparison failed.')
        self._independent_source_checks.append(dict(points=len(ids),stress=float(max(difference))))
        return value.stress

    def _assemble_sources(self):
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np))
        offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        components=[(0,0),(1,1),(0,1)] if self.d==2 else [(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)]
        for source,(k,cell,parameters) in enumerate(self.bindings):
            r=self.regions[k];columns=slice(source*self.kp,(source+1)*self.kp)
            value,_,checks=constant_source_matrices(r['mesh'].x,cell,r['mat'],self.pindices)
            self.Q[offsets[k]:offsets[k+1],columns]=value.reshape(-1,self.kp)/self.length
            self.source_reports.extend(checks)
            ids=self.region_cells[k]
            _,strain,checks=constant_source_matrices(self._cell_points(ids),cell,r['mat'],self.pindices,gradient=True)
            for j,i in enumerate(ids):self.R[i*self.ke:(i+1)*self.ke,columns]=np.array([strain[j,a,b] for a,b in components])
            self.source_reports.extend(checks)

    def _assemble(self):
        start=time.perf_counter();bundle=self.boundary_bundle
        self.L=np.empty((self.ne,self.n))
        if bundle is None:
            self.gravity=[gravity_boundary(r['mesh'],r['mat'])[0] if self.d==2 and all(r['mesh'].planar) else boundary_rhs(r['mesh'],r['mat'])[0] for r in self.regions]
            self.b=(np.concatenate([g.ravel() for g in self.gravity])-self.apply(self.u0,self.t0))/self.length
            self.A=self.actions.operator() if self.method=='reduced_matrix_free' else np.empty((self.n,self.n))
        else:self.gravity=list(bundle.gravity);self.b=bundle.b;self.A=bundle.A
        self.known_strain=self._point_strains(self.u0,self.t0,True)
        for j in range(self.n):
            z=np.zeros(self.n);z[j]=self.length;u,t=self.decode(z)
            if bundle is None and self.method=='reduced_lu':self.A[:,j]=self.apply(u,t)/self.length
            self.L[:,j]=self._point_strains(u,t)
        self._assemble_sources()
        if self.method=='reduced_lu':
            if bundle is None:
                try:
                    with warnings.catch_warnings():warnings.simplefilter('error',LinAlgWarning);self.lu=lu_factor(self.A)
                except (LinAlgWarning,ValueError,np.linalg.LinAlgError) as exc:raise NonlinearError('SINGULAR_ELASTIC_BLOCK','Cannot factor adaptive fixed elastic block.') from exc
                self.factorizations=1;self.zb=self.elastic_inverse(self.b,1e-13)
            else:self.lu=bundle.lu;self.zb=bundle.zb
            self.Zp=self.elastic_inverse(self.Q,1e-13);self.S=self.L@self.Zp+self.R
            self.epsilon_elastic=self.L@self.zb+self.known_strain
        if bundle is None:
            self.boundary_bundle=BoundaryBundle(self._boundary_signature,self.method,tuple(r.copy() for r in self.regions),tuple(self.pairs),frozenset(self.paired),tuple(self.gravity),self.b,self.A,getattr(self,'lu',None),getattr(self,'zb',None))
        self.assembly_seconds=time.perf_counter()-start
