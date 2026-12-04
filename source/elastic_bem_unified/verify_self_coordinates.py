"""Short self elements: exact geometry differences and independent Kelvin integrals."""
import hashlib,json,subprocess,time,traceback
from decimal import Decimal,localcontext
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
from elasticbem import Material,Mesh,Dense,FMM
from elasticbem.gravity import boundary_rhs
from elasticbem.gravity_fmm import GravityFMM

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/self_coordinates'
BASE='842a0d65cec0494158dbf1521afa99a31e712c71'


def mesh2(length,curved=False,shift=None,order=48):
    corners=np.array([[0.,0.],[1.,0.],[1.+length,0.],[2.,0.],[2.,1.],[0.,1.]])
    v=corners.tolist();elements=[]
    for i in range(len(corners)):
        b=(i+1)%len(corners);mid=(corners[i]+corners[b])/2
        if i==1 and curved:mid[1]-=length/8
        v.append(mid.tolist());elements.append([i,len(v)-1,b])
    vertices=np.array(v)+(np.zeros(2) if shift is None else np.asarray(shift))
    return Mesh(vertices,elements,2,2,dict(boundary_order=order,boundary_de_level=3))


def line_reference(length,s0,curved,mat):
    # Work with dimensionless geometry before multiplying by length/mu. This
    # quadrature never evaluates the production Kelvin/shape/DE functions.
    nu=mat.nu;mu=mat.E/(2*(1+nu));I=np.eye(2);result=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            def f(s):
                delta=s-s0;v=np.array([delta/2,delta*(s+s0)/8 if curved else 0.])
                radius=np.linalg.norm(v);jac=np.hypot(.5,s/4 if curved else 0.)
                return (-(3-4*nu)*I[i,j]*(np.log(length/mat.log_reference)+np.log(radius))+v[i]*v[j]/radius**2)*jac
            result[i,j]=quad(f,-1,1,points=[s0],epsabs=1e-10,epsrel=1e-11,limit=300)[0]
    return length*result/(8*np.pi*mu*(1-nu))


def legacy_module():
    source=subprocess.check_output(['git','show',f'{BASE}:source/elastic_bem_unified/elasticbem/operators.py'],cwd=REPO,text=True)
    namespace=dict(__name__='elasticbem._old_self_operators',__package__='elasticbem');exec(compile(source,'pre-fix-operators.py','exec'),namespace)
    return namespace


def self_elements():
    old=legacy_module();mat=Material(dimension=2);rows=[];reproduced=0
    for length in (2.**-12,2.**-20,2.**-28):
        for curved in (False,True):
            mesh=mesh2(length,curved);before=None
            try:old['Dense'](mesh,mat)
            except ValueError as exc:
                assert 'Coincident kernel coordinates' in str(exc);before=str(exc);reproduced+=1
            op=Dense(mesh,mat);errors=[];absolute=[]
            for k,param in enumerate(mesh.param_nodes):
                i=3+k;actual=op.Gmatrix[2*i:2*i+2,6:12].reshape(2,3,2).sum(axis=1)
                ref=line_reference(length,float(param[0]),curved,mat)
                errors.append(float(np.linalg.norm(actual-ref)/np.linalg.norm(ref)));absolute.append(float(np.max(abs(actual-ref))))
            assert max(errors)<1e-8,errors
            shifted=Dense(mesh2(length,curved,shift=[1e6,-2e6]),mat)
            np.testing.assert_array_equal(op.Gmatrix,shifted.Gmatrix);np.testing.assert_array_equal(op.Hmatrix,shifted.Hmatrix)
            rng=np.random.default_rng(17);u=rng.normal(size=mesh.x.shape);t=rng.normal(size=mesh.x.shape)*mat.E
            fmm=FMM(mesh,mat,p=8,leaf=3,theta=.1)
            actual=fmm.apply(t,u);reference=op.apply(t,u)
            error=float(np.linalg.norm(actual-reference)/np.linalg.norm(reference));assert error<1e-12
            rows.append(dict(length=length,curved=curved,legacy_error=before,self_constant_traction_relative_errors=errors,
                             self_absolute_errors_m_per_kPa=absolute,shifted_matrices_bitwise=True,dense_fmm_relative_error=error))
    assert reproduced>=4,reproduced
    return dict(cases=rows,reproduced_failures=reproduced)


def odd_order():
    mesh=mesh2(.25,order=9);mat=Material(dimension=2);old=legacy_module()
    try:old['Dense'](mesh,mat)
    except ValueError as exc:assert 'Coincident' in str(exc)
    else:raise AssertionError('Expected old odd-order self-collocation failure.')
    odd=Dense(mesh,mat);even=Dense(mesh2(.25,order=8),mat)
    for i in range(len(mesh.x)):
        e=i//3;np.testing.assert_array_equal(odd.Gmatrix[2*i:2*i+2,6*e:6*(e+1)],even.Gmatrix[2*i:2*i+2,6*e:6*(e+1)])
    return dict(old_failure_reproduced=True,self_blocks_bitwise_even_odd=True)


def curved_gravity():
    mesh=mesh2(2.**-28,True);mat=Material(dimension=2,gamma=20.)
    direct,report=boundary_rhs(mesh,mat)
    op=GravityFMM(mesh,mat,mesh.x,leaf=2,theta=.1,max_points=5_000_000);u,g=op.evaluate()
    error=float(np.linalg.norm(u-direct)/np.linalg.norm(direct));assert error<1e-8,error
    assert np.isfinite(g).all()
    return dict(relative_direct_fmm_displacement_error=error,direct=report,fmm=op.report,gradient_finite=True)


def exact_quadratic_geometry3d():
    from verify import sphere
    original=sphere(0);mesh=Mesh(original.vertices*2.**-16+1e6,original.elements,3,2)
    maximum=0.;lost=0;count=0
    def weights(point):
        a,b=map(Decimal.from_float,map(float,point));c=Decimal(1)-a-b
        return [c*(2*c-1),a*(2*a-1),b*(2*b-1),4*c*a,4*a*b,4*b*c]
    with localcontext() as context:
        context.prec=70
        for e in range(mesh.ne):
            relative=mesh.curves[e]-mesh.curves[e,0]
            for st in mesh.param_nodes:
                for h in (1e-5,1e-12,1e-14):
                    s=st+np.array([h,-.7*h]);W=weights(s);W0=weights(st)
                    ref=np.array([float(sum((a-b)*Decimal.from_float(float(v)) for a,b,v in zip(W,W0,relative[:,j]))) for j in range(3)])
                    actual=mesh.separation(e,s[None],np.zeros(3),st)[0]
                    error=float(np.linalg.norm(actual-ref)/np.linalg.norm(ref));maximum=max(maximum,error);assert error<5e-14,error
                    rounded=mesh.geometry(e,s[None])[0][0]-mesh.geometry(e,st[None])[0][0]
                    if not np.any(rounded):lost+=1
                    count+=1
    assert lost>0
    return dict(samples=count,maximum_relative_error_against_70_digit_geometry=maximum,rounded_world_differences_lost=lost)


def curved_gravity3d():
    from verify import sphere
    mesh=sphere(0);mat=Material(dimension=3,gamma=20.)
    direct,checks=boundary_rhs(mesh,mat)
    op=GravityFMM(mesh,mat,mesh.x,leaf=2,theta=.1,max_points=20_000_000)
    u,g=op.evaluate();error=float(np.linalg.norm(u-direct)/np.linalg.norm(direct));assert error<1e-8,error
    assert np.isfinite(g).all()
    indices=np.array([47,1,25]);subset=GravityFMM(mesh,mat,mesh.x[indices],leaf=2,theta=.1)
    partial_u,partial_g=subset.evaluate()
    partial_error=max(float(np.linalg.norm(partial_u-u[indices])/np.linalg.norm(u[indices])),
                      float(np.linalg.norm(partial_g-g[indices])/np.linalg.norm(g[indices])))
    assert partial_error<1e-12,partial_error
    return dict(relative_direct_fmm_displacement_error=error,direct=checks,fmm=op.report,gradient_finite=True,
                reordered_subset_relative_error=partial_error,subset_default_budget_points=subset.report['evaluated_points'])


def healthy_matrices_unchanged():
    from generate_examples import box_mesh
    from verify import sphere
    old=legacy_module();rows=[]
    for d,order in ((2,0),(2,2),(3,0),(3,2)):
        v,e,_=box_mesh(d,1,order=order);mesh=Mesh(v,e,d,order);mat=Material(dimension=d)
        before=old['Dense'](mesh,mat);after=Dense(mesh,mat)
        np.testing.assert_array_equal(after.Gmatrix,before.Gmatrix);np.testing.assert_array_equal(after.Hmatrix,before.Hmatrix)
        rows.append(dict(dimension=d,order=order,geometry='box',G_H_bitwise=True))
    mesh=sphere(0);mat=Material(dimension=3)
    before=old['Dense'](mesh,mat);after=Dense(mesh,mat)
    np.testing.assert_array_equal(after.Gmatrix,before.Gmatrix);np.testing.assert_array_equal(after.Hmatrix,before.Hmatrix)
    rows.append(dict(dimension=3,order=2,geometry='curved sphere',G_H_bitwise=True))
    return rows


def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[];start=time.perf_counter()
    with threadpool_limits(1):
        for name,fn in [('short straight/curved self elements',self_elements),('odd Gauss self collocation',odd_order),('short curved gravity self action',curved_gravity),('exact quadratic 3D local geometry',exact_quadratic_geometry3d),('curved 3D gravity boundary self action',curved_gravity3d),('healthy matrices match committed source',healthy_matrices_unchanged)]:
            now=time.perf_counter()
            try:row=dict(test=name,status='PASS',detail=fn())
            except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-now;cases.append(row);print(json.dumps(row),flush=True)
    result=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,seconds=time.perf_counter()-start,
                source_sha256_lf={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
