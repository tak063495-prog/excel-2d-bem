"""Reproducible P7 source hierarchy/action regressions; not a release gate.

This report covers independent source actions. Coupled histories, performance,
compatibility and the final static review are separate required P7 evidence.
"""
import copy,hashlib,itertools,json,platform,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem import Material,Mesh
from elasticbem.source_tree import SourceTargetPlan
from elasticbem.source_fmm import SourceFMM
from elasticbem.material import kernels,gradients
from elasticbem.gravity_fmm import GravityFMM
from elasticbem.plastic_fmm import PlasticFMM
from elasticbem.constant_source_action import ConstantSourceAction
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.plastic_integrals import source_fields,source_displacement
from elasticbem.constitutive_mc import tensor
from generate_examples import box_mesh
from verify_gravity import surface_at

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P7'


def relative(a,b,floor=1e-15):return float(np.linalg.norm(np.asarray(a)-b)/max(np.linalg.norm(b),floor))


def field_evidence(name,**arrays):
    folder=OUT/'action_arrays';folder.mkdir(parents=True,exist_ok=True)
    path=folder/(name+'.npz');np.savez_compressed(path,**arrays)
    return dict(file=str(path.relative_to(REPO) if path.is_relative_to(REPO) else path),sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def partitions():
    results=[];rng=np.random.default_rng(331)
    for d in (2,3):
        x=rng.random((81,d));centers=rng.random((67,d));radius=rng.uniform(.001,.1,(67,1))
        bounds=np.stack([centers-radius,centers+radius],axis=1)
        # One very large source owns targets despite its small centroid cloud.
        bounds[0]=[-np.ones(d),np.ones(d)*2]
        plan=SourceTargetPlan(x,centers,bounds,leaf=4,theta=.4)
        count=np.zeros((len(x),len(centers)),int)
        for a,b in plan.near+plan.far:count[np.ix_(a.ids,b.ids)]+=1
        assert np.all(count==1)
        for nodes,source in ((plan.source_nodes,True),(plan.target_nodes,False)):
            for node in nodes:
                data=plan.bounds[node.ids] if source else plan.targets[node.ids,None]
                assert np.all(abs(data-node.center)<=node.half)
                for child in node.children:assert max(abs(child.center-node.center))+child.half<=node.half
        assert not any(0 in b.ids for a,b in plan.far)
        assert plan.stats()['near_pairs']+plan.stats()['far_pairs']==len(x)*len(centers)
        results.append(plan.stats())
    return results


def point_forces(d):
    rng=np.random.default_rng(18);s=rng.random((48,d));x=rng.random((52,d))*3
    force=rng.normal(size=(len(s),2,d));rows=[]
    for p,theta,leaf in ((4,.55,4),((8 if d==2 else 6),.25,4),((8 if d==2 else 6),.25,8)):
        plan=SourceTargetPlan(x,s,np.stack([s,s],axis=1),leaf=leaf,theta=theta)
        engine=SourceFMM(plan,Material(dimension=d),p=p,cache_mb=16)
        moments={n.number:np.einsum('nq,ncj->qcj',engine.cheb.basis(plan.centers[n.ids],n.center,n.half),force[n.ids]) for n in plan.source_leaves}
        far=engine.far(moments,2);reference=np.zeros_like(far);near=np.zeros_like(far)
        for is_near,blocks in ((False,plan.far),(True,plan.near)):
            dst=near if is_near else reference
            for a,b in blocks:
                U=kernels(plan.targets[a.ids],plan.centers[b.ids],engine.mat,traction=False)[0]
                du=np.array([gradients(z,plan.centers[b.ids],np.zeros((len(b.ids),d)),engine.mat,traction=False)[0] for z in plan.targets[a.ids]])
                dst[a.ids,:,:d]+=np.einsum('nmij,mcj->nci',U,force[b.ids])
                dst[a.ids,:,d:]+=np.einsum('nmijl,mcj->ncil',du,force[b.ids]).reshape(len(a.ids),2,d*d)
        errors=dict(far_u=relative(far[:,:,:d],reference[:,:,:d]),far_gradient=relative(far[:,:,d:],reference[:,:,d:]),
                    full_u=relative((far+near)[:,:,:d],(reference+near)[:,:,:d]),full_gradient=relative((far+near)[:,:,d:],(reference+near)[:,:,d:]))
        assert plan.far
        if theta==.25:assert max(errors.values())<1e-5,errors
        rows.append(dict(p=p,theta=theta,leaf=leaf,errors=errors,
                         absolute_error_max=dict(u=float(np.max(abs(far[:,:,:d]-reference[:,:,:d]))),gradient=float(np.max(abs(far[:,:,d:]-reference[:,:,d:])))),
                         arrays=field_evidence(f'point_{d}d_p{p}_theta{theta}_leaf{leaf}',targets=x,sources=s,forces=force,actual=far+near,reference=reference+near),
                         acceptance='calibration only' if theta==.55 else 'PASS',stats=engine.stats()))
    assert max(rows[1]['errors'].values())<max(rows[0]['errors'].values())
    return rows


def gravity(d,order):
    v,e,_=box_mesh(d,8 if d==2 else 4,order=order);mesh=Mesh(v,e,d,order)
    mat=Material(dimension=d,gamma=20.,gravity_direction=tuple(np.arange(1,d+1)))
    rng=np.random.default_rng(342)
    x=np.r_[rng.uniform(.1,.9,(5,d)),np.full((1,d),3.),mesh.x[:1],np.full((1,d),.0001)]
    op=GravityFMM(mesh,mat,x,leaf=1,theta=.25,max_points=20_000_000)
    u,g=op.evaluate();ref=[surface_at(z,mesh,mat) for z in x]
    ur=np.array([a[0] for a in ref]);gr=np.array([a[1] for a in ref])
    errors=dict(u=relative(u,ur),gradient=relative(g,gr))
    assert max(errors.values())<1e-5,errors
    assert op.plan.far,op.report
    assert not op.report['fmm_error_certified']
    return dict(errors=errors,absolute_error_max=dict(u=float(np.max(abs(u-ur))),gradient=float(np.max(abs(g-gr)))),
                arrays=field_evidence(f'gravity_{d}d_order{order}',targets=x,u=u,u_reference=ur,gradient=g,gradient_reference=gr),stats=op.report)


def plastic_fixture(d,degree,shift=None):
    if d==2:verts=np.array([[0.,0.],[.7,0.],[.6,.6],[0.,.4]])
    else:verts=np.array(list(itertools.product([0.,.6],repeat=3)))
    shift=np.zeros(d) if shift is None else np.asarray(shift)
    cells=[SupportCell(verts+np.eye(d)[0]*k+shift) for k in range(3)]
    rng=np.random.default_rng(21);polys=[]
    for cell in cells:
        coefficients={}
        for ex in itertools.product(range(3),repeat=d):
            if sum(ex)>degree:continue
            a=rng.normal(size=(3,3));a=(a+a.T)*4
            if d==2:a[:2,2]=0.;a[2,:2]=0.
            coefficients[ex]=a
        polys.append(PolynomialStress(cell.center,coefficients))
    x=np.r_[np.array([c.center for c in cells]),np.full((1,d),12.)+shift,np.full((1,d),-9.)+shift]
    return cells,polys,x


def plastic(d,state,degree):
    cells,polys,x=plastic_fixture(d,degree);mat=Material(dimension=d,state=state)
    op=PlasticFMM(x,cells,mat,degree=degree,leaf=1,theta=.08,cache_mb=16)
    result=op.evaluate(polys);refs=[source_fields(x,c,p,mat) for c,p in zip(cells,polys)]
    ur=sum(r.displacement for r in refs);gr=sum(r.gradient for r in refs);sr=sum(r.stress for r in refs)
    errors=dict(u=relative(result.displacement,ur),gradient=relative(result.gradient,gr),stress=relative(result.stress,sr),
                far_u=relative(result.displacement[-2:],ur[-2:]),far_gradient=relative(result.gradient[-2:],gr[-2:]),far_stress=relative(result.stress[-2:],sr[-2:]))
    assert max(errors.values())<1e-5,errors
    assert op.plan.far and op.plan.near
    # Interior stress must retain the known local subtraction even when the
    # displacement/gradient far action is nonzero at the same target.
    for i in range(3):
        local=polys[i].effective(mat).evaluate(x[i:i+1])[0]
        np.testing.assert_allclose(mat.stress(result.strain[i])-result.stress[i],local,atol=1e-12)
    du=PlasticFMM(x,cells,mat,degree=degree,leaf=1,theta=.08,displacement_only=True,cache_mb=8).evaluate(polys)
    assert relative(du,result.displacement)<1e-10
    return dict(errors=errors,absolute_error_max=dict(u=float(np.max(abs(result.displacement-ur))),gradient=float(np.max(abs(result.gradient-gr))),stress=float(np.max(abs(result.stress-sr)))),
                arrays=field_evidence(f'plastic_{d}d_{state}_degree{degree}',targets=x,u=result.displacement,u_reference=ur,gradient=result.gradient,gradient_reference=gr,stress=result.stress,stress_reference=sr),stats=op.report)


def fixed_linear(d):
    cells,_,x=plastic_fixture(d,0);mat=Material(dimension=d,state='plane_stress' if d==2 else 'plane_strain')
    components=[0,1,2,3] if d==2 else list(range(6));rng=np.random.default_rng(39)
    v=rng.normal(size=len(cells)*len(components));w=rng.normal(size=len(v));rows=[]
    for strain in (False,True):
        op=ConstantSourceAction(x,cells,mat,components,strain=strain,leaf=1,theta=.08,cache_mb=16)
        a=op.matvec(v);again=op.matvec(v);np.testing.assert_array_equal(a,again)
        error=relative(op.matvec(v+.3*w),a+.3*op.matvec(w));assert error<2e-12,error
        polynomials=[PolynomialStress(c.center,{(0,)*d:mat.E*tensor(np.eye(6)[components].T@row)}) for c,row in zip(cells,v.reshape(len(cells),len(components)))]
        refs=[source_fields(x,c,p,mat) for c,p in zip(cells,polynomials)]
        reference=np.array([sum(r.strain for r in refs)[:,i,j] for i,j in op.indices]).T.ravel() if strain else sum(r.displacement for r in refs).ravel()
        action_error=relative(a,reference);assert action_error<1e-5,action_error
        np.testing.assert_array_equal(op.operator()@np.column_stack([v,v]),np.column_stack([a,a]))
        rows.append(dict(strain=strain,linearity_error=error,direct_error=action_error,absolute_error_max=float(np.max(abs(a-reference))),stats=op.stats()))
    return rows


def shifts_and_faces():
    rows=[]
    for d in (2,3):
        cells,polys,x=plastic_fixture(d,2);mat=Material(dimension=d)
        c2,p2,x2=plastic_fixture(d,2,np.full(d,1e6))
        a=PlasticFMM(x,cells,mat,degree=2,leaf=1,theta=.08).evaluate(polys)
        b=PlasticFMM(x2,c2,mat,degree=2,leaf=1,theta=.08).evaluate(p2)
        err=max(relative(a.displacement,b.displacement),relative(a.stress,b.stress));assert err<2e-7,err
        face=cells[0].vertices[:1]
        try:PlasticFMM(face,cells,mat,degree=2,leaf=1).evaluate(polys)
        except ValueError:pass
        else:raise AssertionError('Ambiguous support-face stress accepted.')
        u=PlasticFMM(face,cells,mat,degree=2,leaf=1,displacement_only=True).evaluate(polys)
        ref=sum(source_displacement(face,c,p,mat)[0] for c,p in zip(cells,polys))
        assert relative(u,ref)<1e-5
        rows.append(dict(dimension=d,translation_error=err,face_displacement_error=relative(u,ref)))
    return rows


def guards():
    s=np.array([[0.,0.],[1.,1.]]);b=np.stack([s,s],axis=1);x=np.array([[.25,.5]])
    plan=SourceTargetPlan(x,s,b);mat=Material(dimension=2)
    calls=[lambda:SourceTargetPlan(x,s,b,leaf=True),lambda:SourceTargetPlan(x,s,b,theta=1),
           lambda:SourceTargetPlan(x.astype(complex),s,b),lambda:SourceFMM(plan,mat,p=0),
           lambda:SourceFMM(plan,mat,memory_mb=.0001),lambda:SourceFMM(plan,mat,mode='bad'),
           lambda:SourceFMM(plan,mat).far({999:np.zeros((64,1,2))}),
           lambda:SourceFMM(plan,mat).far({},channels=True)]
    for fn in calls:
        try:fn()
        except (ValueError,MemoryError):pass
        else:raise AssertionError('Invalid FMM input accepted.')
    v,e,_=box_mesh(2,order=0);mesh=Mesh(v,e,2,0)
    zero=GravityFMM(mesh,Material(dimension=2),mesh.x);u,g=zero.evaluate()
    assert not np.any(u) and not np.any(g)
    try:GravityFMM(mesh,Material(dimension=2,gamma=20),x,max_points=1).evaluate()
    except RuntimeError:pass
    else:raise AssertionError('Quadrature budget ignored.')
    cells,polys,points=plastic_fixture(2,0)
    try:ConstantSourceAction(points[-1:],cells,mat,[0,1,2,3],max_points=1)
    except RuntimeError:pass
    else:raise AssertionError('Constant-source moment point budget ignored.')
    context=[SourceFMM(plan,mat,degree=degree,target_kind=kind,accuracy_tag=accuracy).signature
             for degree,kind,accuracy in ((0,'boundary','a'),(1,'boundary','a'),(0,'interior','a'),(0,'boundary','b'))]
    assert len(set(context))==4
    return dict(rejected=len(calls)+2,zero_gravity_exact=True,distinct_cache_contexts=len(set(context)))


def curved_and_shifted_gravity():
    angles=np.linspace(0,2*np.pi,33)[:-1]
    vertices=np.c_[np.cos(angles),np.sin(angles)]
    elements=[[2*i,2*i+1,(2*i+2)%32] for i in range(16)]
    mesh=Mesh(vertices,elements,2,2);mat=Material(dimension=2,gamma=20.,log_reference=2.5)
    points=np.array([[.1,.2],[-.4,.1],[3.,2.]])
    op=GravityFMM(mesh,mat,points,leaf=1,theta=.2);u,g=op.evaluate()
    refs=[surface_at(x,mesh,mat) for x in points];ur=np.array([r[0] for r in refs]);gr=np.array([r[1] for r in refs])
    err=max(relative(u,ur),relative(g,gr));assert err<1e-5,err
    # Dyadic flat geometry isolates translation roundoff from curved geometry.
    v,e,_=box_mesh(2,8,order=2);m=Mesh(v,e,2,2);p=np.array([[.25,.375],[.75,.625],[2.,3.]])
    a=GravityFMM(m,mat,p,leaf=1).evaluate();b=GravityFMM(Mesh(v+1e6,e,2,2),mat,p+1e6,leaf=1).evaluate()
    shifted=max(relative(a[0],b[0]),relative(a[1],b[1]));assert shifted<1e-9,shifted
    before=op.report['moment_last_change'];again=op.evaluate();np.testing.assert_array_equal(again[0],u)
    assert op.report['moment_last_change']==before
    return dict(curved_error=err,translation_error=shifted,curved_stats=op.report,repeat_bitwise=True)


def curved_gravity3d():
    from verify import sphere
    mesh=sphere(0);mat=Material(dimension=3,gamma=20.,gravity_direction=(1.,2.,-1.))
    points=np.array([[.1,.2,.1],[-.2,.1,.3],[8.,7.,9.]])
    op=GravityFMM(mesh,mat,points,leaf=1,theta=.2,max_points=20_000_000)
    u,g=op.evaluate();refs=[surface_at(x,mesh,mat) for x in points]
    ur=np.array([r[0] for r in refs]);gr=np.array([r[1] for r in refs])
    error=max(relative(u,ur),relative(g,gr),relative(u[-1],ur[-1]),relative(g[-1],gr[-1]))
    assert error<1e-5,error
    assert op.plan.far and not all(mesh.planar)
    return dict(error=error,stats=op.report)


def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[];start=time.perf_counter()
    def check(name,fn):
        now=time.perf_counter()
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-now;cases.append(row);print(json.dumps(row),flush=True)
    with threadpool_limits(1):
        check('conservative exclusive partitions',partitions)
        for d in (2,3):check(f'{d}D point hierarchy and sweep',lambda d=d:point_forces(d))
        for d in (2,3):
            for order in (0,2):check(f'{d}D gravity order{order}',lambda d=d,o=order:gravity(d,o))
        for d,state in ((2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')):
            for degree in range(3):check(f'{d}D {state} polynomial degree{degree}',lambda d=d,s=state,m=degree:plastic(d,s,m))
        for d in (2,3):check(f'{d}D fixed linear near/far action',lambda d=d:fixed_linear(d))
        check('translations and face side limits',shifts_and_faces);check('curved and shifted gravity',curved_and_shifted_gravity)
        check('curved 3D gravity Bernstein envelopes',curved_gravity3d);check('guards',guards)
        pools=threadpool_info()
    sources={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')}
    report=dict(scope='P7 individual source actions only; not full P7 gate',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',
                cases=cases,seconds=time.perf_counter()-start,python=platform.python_version(),platform=platform.platform(),blas=pools,
                base_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_sha256_lf=sources)
    (OUT/'source_actions_report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    print(report['status'],flush=True)
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__':raise SystemExit(main())
