"""Cross-check the elastic predictor against fresh fields before assembling plastic sources."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'source/elastic_bem_unified'))
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.constitutive_mc import tensor


class ElasticPredictorDiagnostic(BenchmarkProblem):
    def _assemble_sources(self):
        # No nonlinear trial is made. For the p=0 predictor the Q/R contribution is zero.
        self.Q=np.zeros((self.n,self.np))
        self.R=np.zeros((self.ne,self.np))


def diagnose(folder,small=False):
    model=json.loads((folder/'input.json').read_text())
    if small:
        from elasticbem.plastic_support import SupportCell
        spec=model['regions'][0]
        locations=[SupportCell(s['vertices']).center for s in spec['plastic_support']]
        ids=[int(np.argmin(np.linalg.norm(locations-np.array(q),axis=1))) for q in [[15.814453125,4.1473388671875],[15.93,4.03],[8.1,3.9]]]
        class ThreePointDiagnostic(ElasticPredictorDiagnostic):
            def _support_cells(self,r,supports):
                return [SupportCell(supports[i]['vertices'],r['name']) for i in ids]
        p=ThreePointDiagnostic(model)
    else:p=ElasticPredictorDiagnostic(model)
    q=p._cell_points(p.region_cells[0])
    u,t=p.decode(p.zb*p.length)
    region=p.regions[0]
    _,stress,reports=fields(q,region['mesh'],region['mat'],u[0],t[0],QuadraturePolicy(batch_far_2d=True))
    assert all(r['converged'] for r in reports)
    mapping=p._strain_maps[0]
    applied=mapping.apply(u[0],t[0],True).reshape(-1,3)
    scalar=(np.einsum('ij,j->i',p.L,p.zb)+p.known_strain).reshape(-1,3)
    values=[]
    for i,(_,cell,par) in enumerate(p.bindings):
        vec=np.zeros(6)
        vec[p.eindices]=p.epsilon_elastic.reshape(-1,p.ke)[i]
        estimated=par.elastic.stress(tensor(vec))
        values.append(dict(point=q[i].tolist(),estimated=estimated.tolist(),fresh=stress[i].tolist(),index=i,
                           applied=applied[i].tolist(),scalar=scalar[i].tolist(),predictor=vec[p.eindices].tolist(),
                           error=float(np.linalg.norm(estimated-stress[i]))))
    worst=max(values,key=lambda a:a['error'])
    suffix='_subset' if small else ''
    np.savez_compressed(folder/f'predictor_vectors{suffix}.npz',points=q,map_apply=applied,scalar=scalar,
                        predictor=p.epsilon_elastic.reshape(-1,3),known=p.known_strain.reshape(-1,3),fresh=stress,
                        map_points=mapping.points,body=mapping.body.reshape(-1,3),L_worst=p.L[3*worst['index']:3*worst['index']+3],
                        U_worst=mapping.U[3*worst['index']:3*worst['index']+3],T_worst=mapping.T[3*worst['index']:3*worst['index']+3],
                        zb=p.zb,u=u[0],t=t[0])
    result=dict(points=len(q),factor=1.,maximum_absolute_fresh_stress=float(abs(stress).max()),worst=worst)
    (folder/f'predictor{suffix}.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder',type=Path)
    parser.add_argument('--subset',action='store_true');args=parser.parse_args()
    with threadpool_limits(1):diagnose(args.folder,args.subset)
