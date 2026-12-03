"""P2: independent Duffy volume/complex-step oracle and physical patch tests."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
import traceback

import numpy as np
import psutil
from numpy.polynomial.legendre import leggauss
from threadpoolctl import threadpool_limits, threadpool_info
from elasticbem import Material, Mesh, fields
from elasticbem.plastic_support import SupportCell, PolynomialStress, validate_supports
from elasticbem.plastic_integrals import source_fields, support_fields, source_displacement
from generate_examples import box_mesh

ROOT=Path(__file__).resolve().parent; REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P2'


def reference_U(delta,mat):
    d=mat.dimension; length=np.sqrt(np.sum(delta**2,axis=-1)); h=delta/length[:,None]
    mu=mat.E/(2*(1+mat.nu)); nu=mat.nu/(1+mat.nu) if d==2 and mat.state=='plane_stress' else mat.nu
    if d==2:
        return (-(3-4*nu)*np.eye(d)*np.log(length[:,None,None]/mat.log_reference)+h[:,:,None]*h[:,None,:])/(8*np.pi*mu*(1-nu))
    return ((3-4*nu)*np.eye(d)+h[:,:,None]*h[:,None,:])/(16*np.pi*mu*(1-nu)*length[:,None,None])


def volume_reference(x,cell,polynomial,mat,order=32):
    """Integrate source-coordinate dU:P through signed volume pyramids.

    Complex-step differentiation of an independent U formula supplies dU;
    no production gradients, surface homogeneity or source local terms are used.
    Radial degree is at most two after Duffy cancellation; Gauss8 is exact.
    """
    d=mat.dimension; z,w=leggauss(order); z=(z+1)/2; w/=2
    radial,rw=leggauss(8);radial=(radial+1)/2;rw/=2
    result=np.zeros(d)
    for ids in cell.mesh.elements:
        vertices=cell.vertices[ids]
        if d==2:
            edge=vertices[1]-vertices[0]; normal=np.array([edge[1],-edge[0]])
            surface=vertices[0]+z[:,None]*edge; weight=w
        else:
            a,b,c=vertices
            zz,tt=np.meshgrid(z,z,indexing='ij')
            surface=(a+zz[...,None]*(b-a)+(1-zz[...,None])*tt[...,None]*(c-a)).reshape(-1,3)
            normal=np.cross(b-a,c-a); weight=(w[:,None]*w[None,:]*(1-zz)).ravel()
        height=(vertices[0]-x)@normal
        if height==0: continue
        delta=(radial[:,None,None]*(surface[None]-x)).reshape(-1,d)
        y=x+delta; P=np.zeros((len(y),3,3))
        for powers,value in polynomial.coefficients.items():
            P+=np.prod((y-polynomial.center)**np.array(powers),axis=1)[:,None,None]*value
        if d==2 and mat.state=='plane_stress':
            P[:,:2,:2]-=mat.nu/(1-mat.nu)*P[:,2,2,None,None]*np.eye(2)
        source=np.zeros((len(y),d)); step=1e-28
        for axis in range(d):
            offset=np.zeros(d,dtype=complex); offset[axis]=1j*step
            derivative=np.imag(reference_U(delta.astype(complex)+offset,mat))/step
            source+=np.einsum('qik,qk->qi',derivative,P[:,:d,axis])
        weights=(height*(rw*radial**(d-1))[:,None]*weight[None]).ravel()
        result+=weights@source
    return result


def polynomial(cell,degree):
    d=cell.dimension; rng=np.random.default_rng(529+d)
    coefficients={(0,)*d:np.array([[12.,2.,0.],[2.,-4.,0.],[0.,0.,3.]])}
    for total in range(1,degree+1):
        for powers in np.ndindex(*([total+1]*d)):
            if sum(powers)!=total: continue
            a=rng.normal(size=(3,3)); a=(a+a.T)/2
            if d==2: a[:2,2]=0.;a[2,:2]=0.
            coefficients[powers]=a
    return PolynomialStress(cell.center,coefficients)


def make_cells():
    return dict(triangle=SupportCell([[0,0],[1,0],[0,1]]),
                quadrilateral=SupportCell([[0,0],[1,0],[1,1],[0,1]]),
                tetrahedron=SupportCell([[0,0,0],[1,0,0],[0,1,0],[0,0,1]]),
                hexahedron=SupportCell([[a,b,c] for a in [0,1] for b in [0,1] for c in [0,1]]))


def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'inputs').mkdir(exist_ok=True)
    cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try: item=dict(test=name,status='PASS',detail=fn())
        except Exception: item=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        item['seconds']=time.perf_counter()-start;cases.append(item);print(json.dumps(item),flush=True)
    def operator_case(name,cell,state,degree):
        d=cell.dimension; mat=Material(dimension=d,state=state); p=polynomial(cell,degree)
        inside=cell.center+np.arange(1,d+1)*.013
        outside=np.full(d,1.7)
        points=np.array([inside,outside])
        result=source_fields(points,cell,p,mat)
        details=[]
        for i,x in enumerate(points):
            coarse_order,fine_order=(64,96) if d==2 else (96,128)
            u=volume_reference(x,cell,p,mat,coarse_order); fine=volume_reference(x,cell,p,mat,fine_order)
            ue=float(np.linalg.norm(result.displacement[i]-fine)/max(np.linalg.norm(fine),1e-8))
            referr=float(np.linalg.norm(u-fine)/max(np.linalg.norm(fine),1e-8))
            assert ue<1e-8 and referr<1e-8,(ue,referr)
            def derivative(h):
                return np.column_stack([(volume_reference(x+np.eye(d)[j]*h,cell,p,mat,fine_order)-volume_reference(x-np.eye(d)[j]*h,cell,p,mat,fine_order))/(2*h) for j in range(d)])
            coarse=derivative(2e-5); fine_grad=derivative(1e-5)
            reference_grad=(4*fine_grad-coarse)/3
            reference_stress=mat.stress((reference_grad+reference_grad.T)/2)
            if result.reports[i]['inside']: reference_stress-=p.effective(mat).evaluate(x[None])[0]
            se=float(np.linalg.norm(result.stress[i]-reference_stress)/max(np.linalg.norm(reference_stress),1.))
            assert se<1e-6,se
            details.append(dict(point=x.tolist(),relative_displacement_error=ue,
                                volume_reference_refinement_relative=referr,
                                relative_stress_error=se,inside=result.reports[i]['inside']))
        manifest=dict(vertices=cell.vertices.tolist(),center=p.center.tolist(),state=state,
                      coefficients=[dict(exponents=list(k),tensor=v.tolist()) for k,v in p.coefficients.items()],
                      points=points.tolist())
        (OUT/'inputs'/f'{name}_{state}_m{degree}.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
        return details
    def patch_case(d,state,constrained=False):
        cell=make_cells()['quadrilateral' if d==2 else 'hexahedron']
        v,e,_=box_mesh(d,1);mesh=Mesh(v,e,d,2);mat=Material(dimension=d,state=state)
        eigen=np.diag([2e-4,-1e-4,3e-4]);eigen[0,1]=eigen[1,0]=2e-5
        if d==2 and state=='plane_strain': eigen[2,2]=0.
        full=Material(dimension=3); P=full.stress(eigen)
        p=PolynomialStress(cell.center,{(0,)*d:P}); effective=p.effective(mat).evaluate(cell.center[None])[0]
        points=np.array([cell.center+np.arange(d)*.02])
        if constrained:
            u=np.zeros_like(mesh.x); t=-mesh.normal@effective[:d,:d].T
            expected_u=np.zeros((1,d)); expected_stress=-effective
        else:
            u=mesh.x@eigen[:d,:d].T;t=np.zeros_like(u)
            expected_u=points@eigen[:d,:d].T;expected_stress=np.zeros((3,3))
        uv,sv,reports=fields(points,mesh,mat,u,t);assert reports[0]['converged']
        result=source_fields(points,cell,p,mat)
        displacement_error=float(np.max(abs(uv+result.displacement-expected_u)))
        stress_error=float(np.max(abs(sv+result.stress-expected_stress)))
        assert displacement_error<1e-8 and stress_error<1e-4,(displacement_error,stress_error)
        return dict(displacement_absolute_error_m=displacement_error,stress_absolute_error_kPa=stress_error)
    def partition_case(d,state):
        whole=make_cells()['quadrilateral' if d==2 else 'hexahedron']; mat=Material(dimension=d,state=state)
        left=whole.vertices.copy();left[:,0]*=.5
        right=left.copy();right[:,0]+=.5
        cells=[SupportCell(left),SupportCell(right)]
        p=polynomial(whole,2);points=np.array([np.full(d,.23),np.full(d,.73),np.full(d,1.7)])
        a=source_fields(points,whole,p,mat);b=support_fields(points,[(c,p) for c in cells],mat)
        np.testing.assert_allclose(a.displacement,b.displacement,atol=1e-12,rtol=1e-8)
        np.testing.assert_allclose(a.stress,b.stress,atol=1e-6,rtol=1e-6)
        return dict(displacement_max_difference_m=float(np.max(abs(a.displacement-b.displacement))),
                    stress_max_difference_kPa=float(np.max(abs(a.stress-b.stress))))
    def validation_case():
        q=make_cells()['quadrilateral']
        for v in [q.vertices[::-1],[[0,0],[1,0],[.2,.1],[0,1]]]:
            try: SupportCell(v)
            except ValueError: continue
            raise AssertionError('Invalid support accepted.')
        shifted=SupportCell(q.vertices+[.25,.25])
        try: validate_supports([q,shifted])
        except ValueError: pass
        else: raise AssertionError('Overlapping supports accepted.')
        try: source_fields([[0.,.5]],q,polynomial(q,0),Material(dimension=2))
        except ValueError: pass
        else: raise AssertionError('Ambiguous support-face stress accepted.')
        try: source_fields([[.23,.31]],q,polynomial(q,0),Material(dimension=2),max_points=1)
        except RuntimeError: pass
        else: raise AssertionError('Insufficient quadrature budget certified.')
        h=make_cells()['hexahedron']
        try: validate_supports([h,SupportCell(h.vertices+.25)])
        except ValueError: pass
        else: raise AssertionError('3D overlap accepted.')
        return 'orientation, convexity, overlap and ambiguous face rejected'
    def translation_case(d,state):
        cell=make_cells()['quadrilateral' if d==2 else 'hexahedron'];p=polynomial(cell,2)
        mat=Material(dimension=d,state=state);shift=np.arange(1,d+1)*1e6
        points=np.array([[.25,.375] if d==2 else [.25,.375,.5],np.full(d,1.5)])
        a=source_fields(points,cell,p,mat)
        shifted=SupportCell(cell.vertices+shift)
        moved=PolynomialStress(p.center+shift,p.coefficients)
        b=source_fields(points+shift,shifted,moved,mat)
        np.testing.assert_allclose(a.displacement,b.displacement,atol=1e-12,rtol=1e-8)
        np.testing.assert_allclose(a.stress,b.stress,atol=1e-6,rtol=1e-6)
        changed=p.recentered(p.center+.125)
        c=source_fields(points,cell,changed,mat)
        np.testing.assert_allclose(a.displacement,c.displacement,atol=1e-12,rtol=1e-8)
        np.testing.assert_allclose(a.stress,c.stress,atol=1e-6,rtol=1e-6)
        return '1e6 translation and polynomial-basis shift preserve source fields'
    def face_case(d,state,discontinuous=False):
        whole=make_cells()['quadrilateral' if d==2 else 'hexahedron']
        vertices=whole.vertices.copy();vertices[:,0]*=.5
        cells=[SupportCell(vertices),SupportCell(vertices+np.r_[.5,np.zeros(d-1)])]
        p=polynomial(whole,0)
        other=PolynomialStress(p.center,{key:2*value for key,value in p.coefficients.items()}) if discontinuous else p
        mat=Material(dimension=d,state=state);jumps=[]
        for offset in [.01,.005]:
            x=np.r_[.5,np.full(d-1,.37)]
            points=np.array([x-np.eye(d)[0]*offset,x+np.eye(d)[0]*offset])
            result=support_fields(points,[(cells[0],p),(cells[1],other)],mat)
            jump=float(np.linalg.norm(result.stress[0,:d,0]-result.stress[1,:d,0]))
            jumps.append(jump)
        assert jumps[1]<.6*jumps[0]+1e-7,jumps
        assert jumps[1]<.05*np.linalg.norm(p.evaluate(whole.center[None])[0]),jumps
        return dict(offsets_m=[.01,.005],traction_jump_kPa=jumps,discontinuous=discontinuous)
    def face_displacement_case(d,state):
        cell=make_cells()['quadrilateral' if d==2 else 'hexahedron'];mat=Material(dimension=d,state=state)
        p=polynomial(cell,2);points=np.array([np.r_[0.,np.full(d-1,.37)],np.zeros(d)])
        actual,reports=source_displacement(points,cell,p,mat)
        errors=[]
        for x,value in zip(points,actual):
            reference=volume_reference(x,cell,p,mat,128)
            error=float(np.linalg.norm(value-reference)/max(np.linalg.norm(reference),1e-8))
            assert error<1e-8,error
            errors.append(error)
        return dict(face_and_corner_relative_errors=errors)
    with threadpool_limits(limits=1):
        for name,cell in make_cells().items():
            states=['plane_strain','plane_stress'] if cell.dimension==2 else ['three_dimensional']
            for state in states:
                for degree in range(3): check(f'{name} {state} m{degree}',lambda n=name,c=cell,s=state,m=degree:operator_case(n,c,s,m))
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            check('free eigenstrain '+state,lambda d=d,s=state:patch_case(d,s))
            check('fully restrained '+state,lambda d=d,s=state:patch_case(d,s,True))
            check('cell subdivision '+state,lambda d=d,s=state:partition_case(d,s))
            check('translation and basis shift '+state,lambda d=d,s=state:translation_case(d,s))
            check('continuous face limits '+state,lambda d=d,s=state:face_case(d,s))
            check('discontinuous face limits '+state,lambda d=d,s=state:face_case(d,s,True))
            check('exact face and corner displacement '+state,lambda d=d,s=state:face_displacement_case(d,s))
        check('support validation',validation_case)
        pools=threadpool_info()
    report=dict(phase='P2',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',
                verified_at=datetime.now(timezone.utc).isoformat(),cases=cases,
                source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),
                process_peak_working_set_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__': raise SystemExit(main())
