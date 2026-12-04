"""B2 actual fixed P1/P2 elastoplastic BEM with nodal eigenstress unknowns.

The P5 residual remains p_node - C:epsilon_p(return_map(epsilon_node)).
Q/R include the full nodal-to-polynomial map, so its derivative participates
in the original reduced/full consistent tangents. No residual averaging.
"""
import hashlib,json
import numpy as np
from .benchmark_problem import BenchmarkProblem
from .elastoplastic import DenseElastoplasticProblem
from .polynomial_state import PolynomialPatch
from .plastic_integrals import source_fields,source_displacement
from .constitutive_mc import tensor
from .plastic_matrices import constant_source_matrices
from .linear_source_matrices import linear_source_columns


class PolynomialBenchmarkProblem(BenchmarkProblem):
    def __init__(self,model,boundary_bundle=None):
        if model.get('dimension')!=2:raise ValueError('Initial high-order nonlinear BEM implementation is2D only.')
        workers=model.get('nonlinear',{}).get('point_workers',1)
        if not isinstance(workers,int) or isinstance(workers,bool) or workers!=1:raise ValueError('Initial high-order dense reference uses point_workers=1.')
        if model.get('nonlinear',{}).get('source_coefficient_stress_atol',1e-8)!=1e-8:raise ValueError('P0 source coefficient roundoff control does not apply to polynomial integration.')
        self.polynomial_groups=[]
        super().__init__(model,boundary_bundle=boundary_bundle)
        identity=dict(model=self.signature,polynomial_state_scheme=1,points=self._cell_points(list(range(self.m))).tolist())
        self.signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    def _support_cells(self,r,supports):
        # Validate actual closed supports exactly once, before expanding state
        # locations. Repeated material locations are not duplicate supports.
        cells=super()._support_cells(r,[dict(s,degree=0) for s in supports]);locations=[];k=next(i for i,v in enumerate(self.regions) if v is r)
        for spec,cell in zip(supports,cells):
            patch=PolynomialPatch(cell,spec.get('degree',0));ids=list(range(len(self.bindings)+len(locations),len(self.bindings)+len(locations)+len(patch.points)))
            self.polynomial_groups.append((k,patch,ids));locations.extend(patch.locations())
        return locations
    def _cell_points(self,ids):return np.array([self.bindings[i][1].center for i in ids])
    def _assemble_sources(self):
        self.Q=np.zeros((self.n,self.np));self.R=np.zeros((self.ne,self.np));offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in self.regions])]
        for k,patch,source_ids in self.polynomial_groups:
            r=self.regions[k];target_ids=self.region_cells[k];points=self._cell_points(target_ids)
            if self.model.get('nonlinear',{}).get('partition_source_fallback') and patch.degree<=1:
                if patch.degree==0:
                    def columns(x,gradient):
                        return constant_source_matrices(x,patch.cell,r['mat'],self.pindices,gradient=gradient,partition_fallback=True)
                else:
                    basis=[]
                    for j in range(len(source_ids)):
                        for index in self.pindices:
                            values=np.zeros((len(source_ids),3,3));values[j]=tensor(np.eye(6)[index])*r['mat'].E
                            basis.append(patch.polynomial(values))
                    def columns(x,gradient):return linear_source_columns(x,patch.cell,basis,r['mat'],gradient)
                cols=slice(source_ids[0]*self.kp,(source_ids[-1]+1)*self.kp)
                u,_,checks=columns(r['mesh'].x,False)
                self.Q[offsets[k]:offsets[k+1],cols]=u.reshape(-1,u.shape[-1])/self.length
                self.source_reports.extend(checks)
                _,eps,checks=columns(points,True)
                for local,i in enumerate(target_ids):self.R[i*self.ke:(i+1)*self.ke,cols]=eps[local,[0,1,0],[0,1,1]]
                self.source_reports.extend(checks)
                continue
            for j,source in enumerate(source_ids):
                for c,index in enumerate(self.pindices):
                    values=np.zeros((len(source_ids),3,3));values[j]=tensor(np.eye(6)[index])*r['mat'].E;P=patch.polynomial(values);column=source*self.kp+c
                    u,reports=source_displacement(r['mesh'].x,patch.cell,P,r['mat'],max_level=8);self.Q[offsets[k]:offsets[k+1],column]=u.ravel()/self.length;self.source_reports.extend(reports)
                    result=source_fields(points,patch.cell,P,r['mat']);self.source_reports.extend(result.reports)
                    for local,i in enumerate(target_ids):self.R[i*self.ke:(i+1)*self.ke,column]=result.strain[local][[0,1,0],[0,1,1]]
    def sources(self,state,k):
        result=[]
        for region,patch,ids in self.polynomial_groups:
            if region!=k:continue
            values=np.array([self.bindings[i][2].elastic.stress(state.plastic_states[i].plastic_strain) for i in ids])
            if not np.any(values):continue
            result.append((patch.cell,patch.polynomial(values)))
        return result
    def _certify_source_displacement(self,points,cell,P,mat):return source_displacement(points,cell,P,mat,max_level=8)[0]
    def _certify_source_stress(self,points,cell,P,mat):return source_fields(points,cell,P,mat).stress
    def certify(self,state):return DenseElastoplasticProblem.certify(self,state)
    def approximation_report(self):
        return dict(physical_supports=len(self.polynomial_groups),material_points=self.m,unknown_eigenstress_values=self.np,
                    groups=[dict(region=k,degree=patch.degree,state_ids=ids,points=patch.points.tolist(),weights=patch.weights.tolist(),Vandermonde_condition=patch.condition,frame_condition=patch.frame_condition) for k,patch,ids in self.polynomial_groups],
                    scope='Fixed triangular nodal P1/P2; independent off-node constitutive/yield monitoring and spatial convergence still required')
