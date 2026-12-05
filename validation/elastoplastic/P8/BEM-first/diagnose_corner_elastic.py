"""Evaluate the accepted first elastic step on every new corner support center."""
import argparse,copy,json
from pathlib import Path
from refine_corner import HERE
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.material import Material
from elasticbem.meshes import Mesh
from elasticbem.plastic_support import SupportCell
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.constitutive_mc import MCParameters
from elasticbem.model import build
from elasticbem.analytic_sources2d import gravity_boundary
from plot_cases import decode


def compare(case,folder,reassemble=False):
    original=HERE.parent/'Case3_typed_continuation' if case==3 else HERE/f'B1/Case{case}_aligned_h05'
    ref=json.loads((original/'input.json').read_text())['regions'][0]
    frame=json.loads((original/'accepted.json').read_text())['frames'][1]
    assert all(not np.any(s['plastic_strain']) for s in frame['coupled']['plastic_states'])
    model=json.loads((folder/'input.json').read_text())
    spec=model['regions'][0]
    if reassemble:
        elastic=copy.deepcopy(model)
        region=elastic['regions'][0]
        region['material']['model']='elastic'
        region['material']['gamma']*=frame['coupled']['factors'][-1]
        region.pop('plastic_support')
        r=build(elastic)[0][0]
        mesh=r['mesh'];mask=r['mask'];assert not np.any(r['values'])
        A=np.where(mask.ravel()[None,:],-r['op'].Gmatrix*r['mat'].E/mesh.scale,r['op'].Hmatrix)
        z=np.linalg.solve(A,gravity_boundary(mesh,r['mat'])[0].ravel()).reshape(-1,2)
        u=np.where(mask,0.,z);t=np.where(mask,z*r['mat'].E/mesh.scale,0.)
    else:
        assert spec['vertices']==ref['vertices'] and spec['elements']==ref['elements'] and spec['boundary_conditions']==ref['boundary_conditions']
        mesh=Mesh(ref['vertices'],ref['elements'],2,2,model['integration'])
        u,t=decode(mesh,ref,frame)
    q=np.stack([SupportCell(s['vertices']).center for s in spec['plastic_support']])
    m=ref['material'];F=frame['strength_factor'];g=frame['coupled']['factors'][-1]
    mat=Material(E=m['E'],nu=m['nu'],gamma=g*m['gamma'],dimension=2,state=model['state'],log_reference=m.get('log_reference',mesh.scale))
    par=MCParameters(m['E'],m['nu'],m['c']/F,np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F)),0.)
    _,s,reports=fields(q,mesh,mat,u,t,QuadraturePolicy(batch_far_2d=True))
    assert all(r['converged'] for r in reports)
    yield_values=np.linalg.eigvalsh(s)[:,::-1]@par.yield_normals.T-par.intercept
    i=int(np.argmax(np.max(yield_values,axis=1)))
    return dict(case=case,F=F,gravity=g,reassembled_elastic_boundary=reassemble,points=len(q),maximum_yield_function=float(yield_values.max()),
                point=q[i].tolist(),stress=s[i].tolist(),maximum_absolute_stress=float(abs(s).max()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('case',type=int);p.add_argument('folder',type=Path)
    p.add_argument('--reassemble',action='store_true');args=p.parse_args()
    with threadpool_limits(1):result=compare(args.case,args.folder,args.reassemble)
    print(json.dumps(result));(args.folder/'elastic_diagnostic.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
