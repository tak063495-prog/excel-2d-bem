"""P8 dense benchmark problem with direct fixed-column assembly.

P6 supplies exact polygon support validation and certified boundary strain
bases. Extracting their BC columns avoids thousands of separate dense matvecs
on fine benchmark boundaries. The reference trial/certification rules are
unchanged; this is not a new kernel, material law or residual tolerance.
"""
import time,warnings
import numpy as np
from scipy.linalg import lu_factor,LinAlgWarning
from .adaptive_problem import AdaptiveProblem,BoundaryBundle
from .elastoplastic import NonlinearError
from .gravity import boundary_rhs
from .analytic_sources2d import gravity_boundary
from .plastic_matrices import constant_source_matrices


class BenchmarkProblem(AdaptiveProblem):
    def __init__(self,model,boundary_bundle=None):
        controls=model.get('nonlinear',{})
        supports=[s for region in model.get('regions',[]) for s in region.get('plastic_support',[])]
        self.relocated=any('virgin_collocation_point' in s for s in supports)
        if self.relocated and (model.get('dimension')!=2 or any(s.get('degree',0)!=0 or 'history_point' in s for s in supports)):
            raise ValueError('Relocated virgin collocation requires 2D P0 supports without retained history points.')
        for option in ('batch_far_fields','partition_source_fallback'):
            if not isinstance(controls.get(option,False),bool):raise ValueError(f'{option} must be boolean.')
        super().__init__(model,boundary_bundle)

    def _cell_points(self,ids):
        if not self.relocated:return super()._cell_points(ids)
        if not hasattr(self,'virgin_locations'):
            locations=super()._cell_points(list(range(self.m))).copy()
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

    def _certify_boundary_fields(self,points,mesh,mat,u,t):
        if self.model.get('nonlinear',{}).get('batch_far_fields',False):
            from .precision import QuadraturePolicy,fields
            return fields(points,mesh,mat,u,t,QuadraturePolicy(batch_far_2d=True))
        return super()._certify_boundary_fields(points,mesh,mat,u,t)

    def _assemble_sources(self):
        tolerance=self.model.get('nonlinear',{}).get('source_coefficient_stress_atol',1e-8)
        if not np.isscalar(tolerance) or isinstance(tolerance,(bool,np.bool_)) or not np.isfinite(tolerance) or not 0<tolerance<=1e-6:
            raise ValueError('Positive source coefficient stress roundoff budget <=1e-6 kPa required.')
        partition=self.model.get('nonlinear',{}).get('partition_source_fallback',False)
        if tolerance==1e-8 and not partition:return super()._assemble_sources()
        # This bounds unit-p coefficient evaluation, not actual-state stress.
        # Actual accepted fields still use the original independent fresh
        # all-point certificate and its unchanged physical residual gates.
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np))
        offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        components=[(0,0),(1,1),(0,1)] if self.d==2 else [(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)]
        for source,(k,cell,parameters) in enumerate(self.bindings):
            r=self.regions[k];columns=slice(source*self.kp,(source+1)*self.kp)
            value,_,checks=constant_source_matrices(r['mesh'].x,cell,r['mat'],self.pindices,stress_atol=tolerance,partition_fallback=partition)
            self.Q[offsets[k]:offsets[k+1],columns]=value.reshape(-1,self.kp)/self.length;self.source_reports.extend(checks)
            ids=self.region_cells[k]
            _,strain,checks=constant_source_matrices(self._cell_points(ids),cell,r['mat'],self.pindices,gradient=True,stress_atol=tolerance,partition_fallback=partition)
            for j,i in enumerate(ids):self.R[i*self.ke:(i+1)*self.ke,columns]=np.array([strain[j,a,b] for a,b in components])
            self.source_reports.extend(checks)

    def _assemble(self):
        start=time.perf_counter();bundle=self.boundary_bundle
        self.L=np.zeros((self.ne,self.n))
        if bundle is None:
            self.gravity=[gravity_boundary(r['mesh'],r['mat'])[0] if self.d==2 and all(r['mesh'].planar) else boundary_rhs(r['mesh'],r['mat'])[0] for r in self.regions]
            self.b=(np.concatenate([g.ravel() for g in self.gravity])-self.apply(self.u0,self.t0))/self.length
            self.A=np.zeros((self.n,self.n)) if self.method=='reduced_lu' else self.actions.operator()
        else:self.gravity=list(bundle.gravity);self.b=bundle.b;self.A=bundle.A
        self.known_strain=self._point_strains(self.u0,self.t0,True)
        offsets=self.actions.offsets
        point_rows={k:(np.asarray(ids)[:,None]*self.ke+np.arange(self.ke)).ravel() for k,ids in enumerate(self.region_cells) if ids}
        def column(k,i,j,c,traction,scale,sign=1.):
            index=self.d*i+j;r=self.regions[k]
            amplitude=self.length*scale*sign if traction else self.length
            if bundle is None and self.method=='reduced_lu':
                matrix=r['op'].Gmatrix if traction else r['op'].Hmatrix
                # Keep the established multiply/add/divide order of the
                # length-scaled basis action, rather than simplify it.
                value=matrix[:,index]*(-amplitude if traction else amplitude)
                self.A[offsets[k]:offsets[k+1],c]=(value+np.zeros(len(value)))/self.length
            if k in point_rows:
                mapping=self._strain_maps[k];matrix=mapping.T if traction else mapping.U
                value=matrix[:,index]*amplitude
                self.L[point_rows[k],c]=value+np.zeros(len(value))
        for kind,nodes,c,scale in self.groups:
            if kind=='external':
                k,i=nodes[0]
                for j in range(self.d):column(k,i,j,c+j,bool(self.regions[k]['mask'][i,j]),scale)
            else:
                for position,(k,i) in enumerate(nodes):
                    for j in range(self.d):
                        column(k,i,j,c+j,False,scale)
                        column(k,i,j,c+self.d+j,True,scale,1. if position==0 else -1.)
        self._assemble_sources()
        if self.method=='reduced_lu':
            if bundle is None:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',LinAlgWarning);self.lu=lu_factor(self.A)
                except (LinAlgWarning,ValueError,np.linalg.LinAlgError) as exc:
                    raise NonlinearError('SINGULAR_ELASTIC_BLOCK','Cannot factor fixed benchmark elastic block.') from exc
                self.factorizations=1;self.zb=self.elastic_inverse(self.b,1e-13)
            else:self.lu=bundle.lu;self.zb=bundle.zb
            self.Zp=self.elastic_inverse(self.Q,1e-13);self.S=self.L@self.Zp+self.R
            self.epsilon_elastic=self.L@self.zb+self.known_strain
        if bundle is None:
            self.boundary_bundle=BoundaryBundle(self._boundary_signature,self.method,tuple(r.copy() for r in self.regions),
                tuple(self.pairs),frozenset(self.paired),tuple(self.gravity),self.b,self.A,getattr(self,'lu',None),getattr(self,'zb',None))
        self.assembly_seconds=time.perf_counter()-start
