"""P7 explicit opt-in FMM sources and boundary A^{-1} in P5 reduction.

The boundary-to-interior strain map L is explicitly assembled and reported.
Q/R and A use linear actions; no global dense source/boundary matrix or Schur
matrix is assembled. Final acceptance uses independently direct boundary and
source actions, with the original P4 physical residual gates unchanged.
"""
import copy,time
import numpy as np
from scipy.sparse.linalg import LinearOperator
from .elastic_elimination import ReducedElastoplasticProblem
from .elastoplastic import NonlinearError
from .model import build
from .operators import blocks
from .constant_source_action import ConstantSourceAction
from .gravity_fmm import GravityFMM
from .gravity import boundary_rhs
from .interior_maps import BoundaryStrainMap
from .adaptive_problem import BoundaryBundle,boundary_key


class _DirectBoundary:
    def __init__(self,mesh,mat):self.mesh=mesh;self.mat=mat
    def apply_split(self,t,u):
        mesh=self.mesh;ids=np.arange(len(mesh.x))
        traction=np.zeros_like(mesh.x);displacement=np.zeros_like(mesh.x)
        for start in range(0,len(ids),4):
            rows=ids[start:start+4];G,T=blocks(mesh,rows,ids,self.mat)
            traction[rows]=np.einsum('nsij,sj->ni',G,t)
            displacement[rows]=(np.einsum('nsij,sj->ni',T,u)
                                -np.einsum('nij,nj->ni',T.sum(axis=1),u[rows]))
        return displacement,traction


class FMMElastoplasticProblem(ReducedElastoplasticProblem):
    def __init__(self,model,boundary_bundle=None):
        adaptive=model.get('adaptive_support')
        if adaptive is not None and (not isinstance(adaptive,dict) or adaptive.get('enabled',True)):
            raise ValueError('P7 fixed-support FMM does not yet implement adaptive replay.')
        config=model.get('plastic_fmm',{})
        allowed={'p','leaf','theta','cache_mb','memory_mb','rtol','u_atol','stress_atol','max_points'}
        if not isinstance(config,dict) or set(config)-allowed:raise ValueError('Unknown plastic_fmm controls.')
        if boundary_bundle is not None and not isinstance(boundary_bundle,BoundaryBundle):raise ValueError('Invalid fixed FMM boundary bundle.')
        self.boundary_bundle=boundary_bundle
        self.source_controls=dict(config);self.source_controls.setdefault('theta',.18)
        self.source_controls.setdefault('leaf',4)
        normalized=copy.deepcopy(model)
        normalized.setdefault('nonlinear',{})['method']='reduced_matrix_free'
        super().__init__(normalized)

    def _validate_backend(self,model):
        if model.get('solver',{}).get('backend')!='fmm':
            raise ValueError('reduced_fmm requires explicit solver.backend=fmm; automatic selection is not calibrated.')

    def _build_boundary(self,model):
        model=copy.deepcopy(model);settings=model.setdefault('solver',{})
        settings['backend']='fmm';settings.setdefault('p',8 if self.d==2 else 6)
        settings.setdefault('theta',.18);settings.setdefault('leaf',4)
        self._boundary_signature=boundary_key(model)
        if self.boundary_bundle is not None:
            bundle=self.boundary_bundle
            if bundle.signature!=self._boundary_signature or bundle.method!='reduced_fmm':
                raise ValueError('FMM boundary geometry/material/BC/accuracy changed; bundle cannot be reused.')
            return [r.copy() for r in bundle.regions],list(bundle.pairs),set(bundle.paired)
        return build(model)

    def _assemble(self):
        start=time.perf_counter();self.gravity=[];self.gravity_reports=[];self.source_actions=[]
        if self.boundary_bundle is None:
            for r in self.regions:
                controls={k:v for k,v in self.source_controls.items() if k not in ('u_atol','stress_atol')}
                controls['atol']=self.source_controls.get('u_atol',1e-13)
                op=GravityFMM(r['mesh'],r['mat'],r['mesh'].x,**controls)
                self.gravity.append(op.evaluate()[0]);self.gravity_reports.append(op.report)
            self.b=(np.concatenate([v.ravel() for v in self.gravity])-self.apply(self.u0,self.t0))/self.length
        else:
            self.gravity=list(self.boundary_bundle.gravity);self.b=self.boundary_bundle.b
            self.gravity_reports=[dict(reused_fixed_boundary_bundle=True) for r in self.regions]
        # L remains an explicit finite map. Its setup/memory and every final
        # direct certification are included in end-to-end timings, never hidden
        # in an FMM-only speed claim.
        maps=[];self.known_strain=np.zeros(self.ne)
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:maps.append(None);continue
            mapping=BoundaryStrainMap(self._cell_points(ids),r['mesh'],r['mat'],
                       u_scale=self.length,t_scale=r['mat'].E,stress_tol=1e-7)
            maps.append(mapping)
            known=mapping.apply(self.u0[k],self.t0[k],True).reshape(len(ids),self.ke)
            for row,index in enumerate(ids):self.known_strain[index*self.ke:(index+1)*self.ke]=known[row]
        self.L=np.empty((self.ne,self.n))
        for j in range(self.n):
            z=np.zeros(self.n);z[j]=self.length;uu,tt=self.decode(z);column=np.zeros(self.ne)
            for k,mapping in enumerate(maps):
                if mapping is None:continue
                ids=self.region_cells[k];values=mapping.apply(uu[k],tt[k]).reshape(len(ids),self.ke)
                for row,index in enumerate(ids):column[index*self.ke:(index+1)*self.ke]=values[row]
            self.L[:,j]=column
        self.A=self.actions.operator();self._assemble_sources()
        if self.boundary_bundle is None:
            self.b.setflags(write=False)
            for value in self.gravity:value.setflags(write=False)
            self.boundary_bundle=BoundaryBundle(self._boundary_signature,'reduced_fmm',tuple(r.copy() for r in self.regions),
                tuple(self.pairs),frozenset(self.paired),tuple(self.gravity),self.b,self.A,None,None)
        self.assembly_seconds=time.perf_counter()-start

    def _assemble_sources(self):
        offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        budget=self.regions[0]['selection']['model_memory_budget_MB']
        boundary=sum(r['selection']['fmm_estimated_MB'] for r in self.regions)
        remaining=budget-boundary-4*self.L.nbytes/1024**2
        count=2*sum(bool(ids) for ids in self.region_cells)
        if remaining<=0 or not count:raise MemoryError('No model memory budget remains for plastic FMM actions.')
        controls=dict(self.source_controls)
        controls['memory_mb']=min(controls.get('memory_mb',512.),remaining/count)
        for k,r in enumerate(self.regions):
            ids=self.region_cells[k]
            if not ids:continue
            cells=[self.bindings[i][1] for i in ids]
            u=ConstantSourceAction(r['mesh'].x,cells,r['mat'],self.pindices,target_kind='boundary',**controls)
            strain=ConstantSourceAction(self._cell_points(ids),cells,r['mat'],self.pindices,strain=True,target_kind='interior_strain',**controls)
            self.source_actions.append((k,ids,u,strain))
        def action(v,strain=False):
            if np.iscomplexobj(v):raise ValueError('Real plastic unknown vector required.')
            v=np.asarray(v,float).reshape(-1);out=np.zeros(self.ne if strain else self.n)
            if v.shape!=(self.np,) or not np.isfinite(v).all():raise ValueError('Matching finite plastic unknown vector required.')
            for k,ids,u,e in self.source_actions:
                local=v.reshape(self.m,self.kp)[ids].ravel()
                if strain:
                    values=e.matvec(local).reshape(len(ids),self.ke)
                    for row,index in enumerate(ids):out[index*self.ke:(index+1)*self.ke]=values[row]
                else:out[offsets[k]:offsets[k+1]]=u.matvec(local)/self.length
            return out
        self.Q=LinearOperator((self.n,self.np),matvec=action,dtype=float)
        self.R=LinearOperator((self.ne,self.np),matvec=lambda v:action(v,True),dtype=float)

    def trial(self,factor,parent):
        try:return super().trial(factor,parent)
        except NonlinearError:raise
        except RuntimeError as exc:
            raise NonlinearError('FMM_ACTION_UNMET',str(exc),dict(parent_preserved=True)) from exc

    def _certify_boundary_actions(self, region, traction, displacement):
        return _DirectBoundary(region['mesh'],region['mat']).apply_split(-traction,displacement)

    def certify(self,state):
        # Independent final direct action. Do not certify FMM accuracy by
        # applying the same approximate operator a second time.
        gravity=self.gravity
        try:
            self.gravity=[boundary_rhs(r['mesh'],r['mat'])[0] for r in self.regions]
            return super().certify(state)
        finally:
            self.gravity=gravity

    def solve_path(self,factors,parent=None):
        regions,u,t,report=super().solve_path(factors,parent)
        report.update(backend='fmm',coupling='reduced_fmm',explicit_boundary_strain_map_MB=self.L.nbytes/1024**2,
                      explicit_local_derivative_storage_MB=self.m*self.kp*self.ke*8/1024**2,
                      explicit_dense_source_matrix=False,source_storage_scope='direct near CSR blocks; may be full in all-near cases',
                      final_certification='direct boundary/source integrals; unchanged P4 gates',
                      gravity_fmm=self.gravity_reports,
                      plastic_fmm=[dict(region=k,displacement=u.stats(),strain=e.stats()) for k,ids,u,e in self.source_actions],
                      automatic_selection=False)
        return regions,u,t,report
