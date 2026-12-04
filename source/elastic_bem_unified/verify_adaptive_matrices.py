"""P6 batched source and boundary maps against independently refined APIs."""
import hashlib,json,platform,subprocess,sys,time,traceback
from pathlib import Path
from datetime import datetime,timezone
from itertools import product
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Material,Mesh,fields,QuadraturePolicy
from elasticbem.constitutive_mc import tensor
from elasticbem.elastoplastic import _elastic_strain
from elasticbem.interior_maps import BoundaryStrainMap
from elasticbem.plastic_matrices import constant_source_matrices
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.plastic_integrals import source_fields,source_displacement
from generate_examples import region

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P6/matrices'

def boundary_case(d,state,gamma):
    spec,_=region('box',d,2 if d==2 else 1);mesh=Mesh(spec['vertices'],spec['elements'],d,2)
    mat=Material(E=30000.,nu=.3,dimension=d,state=state,gamma=gamma)
    points=np.array([[.31]*d,[.67]*d]);mapping=BoundaryStrainMap(points,mesh,mat,1.,mat.E)
    rng=np.random.default_rng(29);u=rng.normal(size=mesh.x.shape)*.001;t=rng.normal(size=mesh.x.shape)*100
    _,stress,reports=fields(points,mesh,mat,u,t,QuadraturePolicy(stress_tol=1e-7,displacement_tol=1e-10,max_points=2000000))
    assert all(p['converged'] for p in reports),reports
    strain=_elastic_strain(stress,mat);pairs=[(0,0),(1,1),(0,1)] if d==2 else [(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)]
    expected=np.array([[s[i,j] for i,j in pairs] for s in strain]).ravel();actual=mapping.apply(u,t,True)
    error=float(np.linalg.norm(actual-expected)/max(np.linalg.norm(expected),1e-12));assert error<1e-8,error
    np.testing.assert_allclose(mapping.apply(np.ones_like(u),np.zeros_like(t)),0.,atol=1e-11,rtol=0)
    return dict(relative_strain_difference=error,gamma=gamma,points=len(points))

def source_case(vertices,state):
    cell=SupportCell(vertices);d=cell.dimension;mat=Material(dimension=d,state=state);components=[0,1,2,3] if d==2 else list(range(6))
    points=np.array([cell.center+.013*np.arange(1,d+1),[1.7]*d]);U,E,reports=constant_source_matrices(points,cell,mat,components,True)
    maximum_u=maximum_e=0.
    for j,c in enumerate(components):
        polynomial=PolynomialStress(cell.center,{(0,)*d:tensor(np.eye(6)[c])*mat.E})
        reference=source_fields(points,cell,polynomial,mat)
        ue=float(np.linalg.norm(U[:,:,j]-reference.displacement)/max(np.linalg.norm(reference.displacement),1e-12))
        ee=float(np.linalg.norm(E[:,:,:,j]-reference.strain)/max(np.linalg.norm(reference.strain),1e-12))
        assert ue<1e-8 and ee<1e-6,(ue,ee);maximum_u=max(maximum_u,ue);maximum_e=max(maximum_e,ee)
    faces=np.array([cell.vertices[0],cell.mesh.curves[0].mean(axis=0)])
    faceU,_,_=constant_source_matrices(faces,cell,mat,components)
    for j,c in enumerate(components):
        P=PolynomialStress(cell.center,{(0,)*d:tensor(np.eye(6)[c])*mat.E})
        ref,_=source_displacement(faces,cell,P,mat)
        assert np.linalg.norm(faceU[:,:,j]-ref)/max(np.linalg.norm(ref),1e-12)<1e-8
    try:constant_source_matrices(faces,cell,mat,components,True)
    except ValueError:pass
    else:raise AssertionError('Ambiguous face strain accepted.')
    try:constant_source_matrices(points,cell,mat,components,max_points=1)
    except RuntimeError:pass
    else:raise AssertionError('Source matrix budget bypassed.')
    return dict(relative_displacement_difference=maximum_u,relative_strain_difference=maximum_e,components=len(components),face_displacement_checked=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    with threadpool_limits(1):
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            for gamma in [0.,20.]:check(f'boundary map {state} gamma{gamma}',lambda d=d,s=state,g=gamma:boundary_case(d,s,g))
        for state in ['plane_strain','plane_stress']:
            for name,vertices in [('tri',[[0,0],[1,0],[0,1]]),('quad',[[0,0],[1,0],[1,1],[0,1]])]:
                check(f'{name} source {state}',lambda v=vertices,s=state:source_case(v,s))
        check('tet source 3D',lambda:source_case([[0,0,0],[1,0,0],[0,1,0],[0,0,1]],'three_dimensional'))
        check('hex source 3D',lambda:source_case(list(product((0,1),repeat=3)),'three_dimensional'))
    report=dict(phase='P6 dense kernel maps',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},environment=dict(python=sys.version,platform=platform.platform()))
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');return int(report['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
