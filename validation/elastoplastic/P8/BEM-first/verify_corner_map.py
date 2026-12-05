"""Check material-point strain maps against fresh quadrature for each linear term."""
import argparse,json
from pathlib import Path
import numpy as np
from dataclasses import replace
from threadpoolctl import threadpool_limits
from refine_corner import HERE
from plot_cases import decode
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.interior_maps import BoundaryStrainMap
from elasticbem.precision import fields


def check():
    folder=HERE/'B1/Case1_aligned_h05'
    model=json.loads((folder/'input.json').read_text())
    r=model['regions'][0];mesh=Mesh(r['vertices'],r['elements'],2,2,model['integration'])
    step=json.loads((folder/'accepted.json').read_text())['frames'][1]
    u,t=decode(mesh,r,step);m=r['material']
    mat=Material(E=m['E'],nu=m['nu'],gamma=m['gamma']*.1,dimension=2,log_reference=mesh.scale)
    q=np.array([[16.07275390625,3.989583333333333],[15.814453125,4.1473388671875],[15.93,4.03],[8.1,3.9]])
    mapping=BoundaryStrainMap(q,mesh,mat,mesh.scale,mat.E)
    result=[]
    for name,uv,tv,gravity in [('rigid_x',0*u+[1.,0.],0*t,False),('rigid_y',0*u+[0.,1.],0*t,False),('displacement',u,0*t,False),('traction',0*u,t,False),('body',0*u,0*t,True),('combined',u,t,True)]:
        v=mapping.apply(uv,tv,gravity).reshape(-1,3)
        strain=np.stack([v[:,0],v[:,2],v[:,2],v[:,1]],axis=1).reshape(-1,2,2)
        computed=mat.stress(strain)
        _,reference,checks=fields(q,mesh,mat if gravity else replace(mat,gamma=0.),uv,tv)
        assert all(c['converged'] for c in checks)
        result.append(dict(term=name,error_kPa=np.linalg.norm(computed-reference,axis=(1,2)).tolist(),mapped=computed.tolist(),fresh=reference.tolist()))
    maximum=max(max(r['error_kPa']) for r in result)
    return dict(points=q.tolist(),terms=result,maximum_error_kPa=maximum,status='PASS' if maximum<1e-8 else 'FAIL')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    with threadpool_limits(1):result=check()
    args.out.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print([(r['term'],r['error_kPa']) for r in result['terms']])
    raise SystemExit(int(result['status']!='PASS'))
