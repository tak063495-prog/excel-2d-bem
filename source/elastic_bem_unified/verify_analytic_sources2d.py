"""P6 exact constant sources vs P2, independent volume U and displacement FD."""
import json,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Material
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.plastic_integrals import source_fields
from elasticbem.analytic_sources2d import constant_source_fields
from verify_plastic_integrals import volume_reference

ROOT=Path(__file__).resolve().parent;OUT=ROOT.parents[1]/'validation/elastoplastic/P6/analytic_sources2d'


def case(vertices,state,shift=0.):
    cell=SupportCell(np.asarray(vertices,float)+shift);mat=Material(dimension=2,state=state,log_reference=.37)
    P=PolynomialStress(cell.center,{(0,0):np.array([[12.,3.,0],[3.,-7.,0],[0,0,4.]])})
    width=np.ptp(cell.vertices,axis=0);face=cell.mesh.curves[0].mean(axis=0);normal=cell.mesh.geometry(0,np.array([[0.]]))[2][0]
    points=np.array([cell.center+.07*width,cell.vertices.max(axis=0)+.4*cell.scale,face-.003*cell.scale*normal])
    actual=constant_source_fields(points,cell,P,mat);expected=source_fields(points,cell,P,mat)
    errors=dict(u=float(np.linalg.norm(actual.displacement-expected.displacement)/np.linalg.norm(expected.displacement)),
                stress=float(np.linalg.norm(actual.stress-expected.stress)/max(np.linalg.norm(expected.stress),1.)))
    assert errors['u']<1e-8 and errors['stress']<1e-6,errors
    if shift==0:
        if width.min()/width.max()<.01:
            # A single extremely flat Duffy pyramid underresolves the angular
            # integrand. Refine the independent volume partition as well.
            volumes=[]
            for n in [81,243]:
                pieces=[SupportCell([[0,i/n],[width[0],i/n],[width[0],(i+1)/n],[0,(i+1)/n]]) for i in range(n)]
                volumes.append(np.array([sum((volume_reference(x,piece,P,mat,32) for piece in pieces),np.zeros(2)) for x in points[:2]]))
            errors['volume_reference_refinement']=float(np.linalg.norm(volumes[0]-volumes[1])/np.linalg.norm(volumes[1]))
            assert errors['volume_reference_refinement']<1e-8,errors
            volume=volumes[-1]
        else:volume=np.array([volume_reference(x,cell,P,mat,128) for x in points[:2]])
        errors['independent_volume_u']=float(np.linalg.norm(actual.displacement[:2]-volume)/np.linalg.norm(volume))
        assert errors['independent_volume_u']<1e-8,errors
        h=1e-4*width.min();gradient=[]
        for axis in range(2):
            delta=np.eye(2)[axis]*h
            gradient.append((constant_source_fields(points+delta,cell,P,mat).displacement-constant_source_fields(points-delta,cell,P,mat).displacement)/(2*h))
        fd=np.stack(gradient,axis=-1);errors['displacement_fd_gradient']=float(np.linalg.norm(actual.gradient-fd)/max(np.linalg.norm(actual.gradient),1e-15))
        assert errors['displacement_fd_gradient']<1e-5,errors
    try:constant_source_fields([face],cell,P,mat)
    except ValueError:pass
    else:raise AssertionError('Ambiguous source face stress accepted.')
    return errors


def run():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    with threadpool_limits(1):
        for state in ['plane_strain','plane_stress']:
            for name,vertices,shift in [('triangle',[[0,0],[1,0],[0,1]],0),('quad',[[0,0],[1,.2],[1.1,1],[.1,.8]],0),('thin strip',[[0,0],[1/243,0],[1/243,1],[0,1]],0),('translated box',[[0,0],[1,0],[1,1],[0,1]],1e6)]:
                start=time.perf_counter()
                try:row=dict(test=f'{state} {name}',status='PASS',detail=case(vertices,state,shift))
                except Exception:row=dict(test=f'{state} {name}',status='FAIL',traceback=traceback.format_exc())
                row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    report=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases)
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');return int(report['status']!='PASS')


if __name__=='__main__':raise SystemExit(run())
