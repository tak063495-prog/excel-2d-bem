"""P4 full dense boundary/plastic coupling against volume-integral reference."""
import contextlib,copy,hashlib,io,json,os,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
import psutil
from scipy.optimize import least_squares
from threadpoolctl import threadpool_limits,threadpool_info
from elasticbem import Material,Mesh,solve_model,fields
from elasticbem.elastoplastic import DenseElastoplasticProblem,NonlinearError
from elasticbem.constitutive_mc import MCParameters,PlasticState,vector,tensor
from elasticbem.io import save
from verify_constitutive_mc import oracle,oracle_plane_stress,compliance
from verify_plastic_integrals import reference_U
from generate_examples import region,two_material_model
from verify_gravity import column_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P4'


def affine_model(d,state,cohesion=10.):
    spec,_=region('block',d,1);mesh=Mesh(spec['vertices'],spec['elements'],d,2)
    epsilon=np.array([[-.002,.006],[.006,-.002]]) if d==2 else np.array([[-.002,.006,.0005],[.006,-.001,.001],[.0005,.001,-.0005]])
    spec['material'].update(model='mohr_coulomb',c=cohesion,phi_deg=0.,psi_deg=0.)
    vertices=[[0,0],[1,0],[1,1],[0,1]] if d==2 else [[a,b,c] for a in [0,1] for b in [0,1] for c in [0,1]]
    spec['plastic_support']=[dict(vertices=vertices)]
    spec['boundary_conditions']=[dict(elements=[e],type=['u']*d,values=(mesh.x[mesh.nfield*e:mesh.nfield*(e+1)]@epsilon.T).tolist()) for e in range(mesh.ne)]
    spec['interior_points']=[[.5]*d]
    model=dict(dimension=d,regions=[spec],solver=dict(backend='dense'),load_steps=[.25,.5,1.,.6,1.1],integration=dict(boundary_order=20,self_order=96))
    if d==2:model['state']=state
    return model,epsilon


def mixed_model(state):
    model=two_material_model(2,state,n=1)
    for k,spec in enumerate(model['regions']):
        spec['boundary_conditions']=[];v=np.array(spec['vertices']);elements=np.array(spec['elements'])
        for e,ids in enumerate(elements):
            points=v[ids]
            if np.all(points[:,0]==0):kind=['u','u'];value=[0.,0.]
            elif np.all(points[:,0]==2):kind=['u','t'];value=[-.02,0.]
            elif np.all(points[:,1]==0) or np.all(points[:,1]==1):kind=['t','u'];value=[0.,0.]
            else:continue
            spec['boundary_conditions'].append(dict(elements=[e],type=kind,values=value))
        if k==0:
            spec['material'].update(model='mohr_coulomb',c=10.,phi_deg=5.,psi_deg=0.)
            spec['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,1],[0,1]])]
    model.update(solver=dict(backend='dense'),load_steps=[.2,.5,1.,.7,1.1],integration=dict(boundary_order=20,self_order=64))
    return model


def volume_moment(x,cell,mat,order=128):
    """Direct volume integral of source dU, not a surface conversion.

    Constant-cell Duffy radial integrands are constant, so one-point Gauss is
    exact radially; angular integration remains numerical and is refined.
    All symmetric source components share the independently computed moment.
    """
    d=mat.dimension;z,w=leggauss(order);z=(z+1)/2;w=w/2
    answer=np.zeros((d,d,d))
    for ids in cell.mesh.elements:
        vertices=cell.vertices[ids]
        if d==2:
            edge=vertices[1]-vertices[0];normal=np.array([edge[1],-edge[0]])
            face=vertices[0]+z[:,None]*edge;weights=w
        else:
            a,b,c=vertices;zz,tt=np.meshgrid(z,z,indexing='ij')
            face=(a+zz[...,None]*(b-a)+(1-zz[...,None])*tt[...,None]*(c-a)).reshape(-1,3)
            normal=np.cross(b-a,c-a);weights=(w[:,None]*w[None,:]*(1-zz)).ravel()
        height=(vertices[0]-x)@normal
        if height==0:continue
        delta=.5*(face-x);jac=height*.5**(d-1)*weights
        for axis in range(d):
            shift=np.zeros(d,dtype=complex);shift[axis]=1j*1e-28
            derivative=np.imag(reference_U(delta.astype(complex)+shift,mat))/1e-28
            answer[:,:,axis]+=np.einsum('q,qij->ij',jac,derivative)
    return answer


def volume_operators(problem):
    Q=np.zeros_like(problem.Q);R=np.zeros_like(problem.R);d=problem.d;offsets=np.r_[0,np.cumsum([r['mesh'].x.size for r in problem.regions])]
    maximum_refinement=0.;start=time.perf_counter()
    for source,(k,cell,p) in enumerate(problem.bindings):
        material=Material(E=1.,nu=p.nu,dimension=d,state=problem.state,log_reference=problem.regions[k]['mat'].log_reference)
        basis=[]
        for component in problem.pindices:
            P=tensor(np.eye(6)[component])
            if d==2 and problem.state=='plane_stress':P[:2,:2]-=p.nu/(1-p.nu)*P[2,2]*np.eye(2)
            basis.append(P[:d,:d])
        for j,x in enumerate(problem.regions[k]['mesh'].x):
            moment=volume_moment(x,cell,material)
            if j in [0,len(problem.regions[k]['mesh'].x)//2]:
                coarse=volume_moment(x,cell,material,96)
                change=float(np.linalg.norm(moment-coarse)/max(np.linalg.norm(moment),1e-12))
                assert change<1e-8,change;maximum_refinement=max(maximum_refinement,change)
            for a,P in enumerate(basis):
                Q[offsets[k]+d*j:offsets[k]+d*(j+1),source*problem.kp+a]=np.einsum('ijk,jk->i',moment,P)/problem.length
        for target in problem.region_cells[k]:
            x=problem.bindings[target][1].center
            def derivative(h):
                return np.stack([(volume_moment(x+np.eye(d)[axis]*h,cell,material)-volume_moment(x-np.eye(d)[axis]*h,cell,material))/(2*h) for axis in range(d)],axis=-1)
            coarse=derivative(cell.scale*1e-4);fine=derivative(cell.scale*5e-5);gradient=(4*fine-coarse)/3
            for a,P in enumerate(basis):
                grad=np.einsum('ijkl,jk->il',gradient,P);strain=(grad+grad.T)/2
                full=np.zeros((3,3));full[:d,:d]=strain
                R[target*problem.ke:(target+1)*problem.ke,source*problem.kp+a]=vector(full)[problem.eindices]
    return Q,R,dict(reference_angular_refinement=maximum_refinement,seconds=time.perf_counter()-start,
                    Q_relative_difference=float(np.linalg.norm(Q-problem.Q)/max(np.linalg.norm(Q),1e-12)),
                    R_relative_difference=float(np.linalg.norm(R-problem.R)/max(np.linalg.norm(R),1e-12)))


def independent_path(problem,factors,Q,R):
    """Different reduced trust-region solver and MC oracle; volume sources.

    The reference solves the elastic block directly for each plastic iterate;
    production P4 solves the full monolithic system. No inverse is formed.
    """
    states=[PlasticState() for _ in problem.bindings];z=np.zeros(problem.n);pold=np.zeros(problem.np);results=[]
    for factor in factors:
        def evaluate(p,return_states=False):
            z=np.linalg.solve(problem.A,factor*problem.b+Q@p)
            epsilon=problem.L@z+R@p+factor*problem.known_strain
            plastic=[];candidate=[]
            for i,(_,cell,parameters) in enumerate(problem.bindings):
                e=np.zeros(6);e[problem.eindices]=epsilon[i*problem.ke:(i+1)*problem.ke];full=tensor(e)
                if problem.state=='plane_stress':stress,ezz=oracle_plane_stress(full[:2,:2],parameters,states[i]);full[2,2]=ezz
                else:stress=oracle(parameters.elastic.stress(full-states[i].plastic_strain),parameters)
                if stress is None:raise AssertionError('Independent coupled reference has no local return.')
                ep=full-compliance(stress,parameters)
                plastic.extend(vector(parameters.elastic.stress(ep))[problem.pindices]/parameters.E)
                candidate.append(PlasticState(full,ep,stress,step=states[i].step+1))
            residual=p-plastic
            return (residual,candidate,z) if return_states else residual
        def objective(p):
            try:return evaluate(p)
            except AssertionError:return np.full(problem.np,1000.+np.linalg.norm(p))
        solved=least_squares(objective,pold,method='trf',ftol=1e-13,xtol=1e-13,gtol=1e-13,max_nfev=200)
        residual,states,z=evaluate(solved.x,True)
        assert np.max(abs(residual))<1e-10,(solved.message,np.max(abs(residual)))
        assert np.max(abs(problem.A@z-Q@solved.x-factor*problem.b))<1e-12
        pold=solved.x
        physical=0.
        for i,(state,(_,cell,parameters)) in enumerate(zip(states,problem.bindings)):
            physical=max(physical,float(np.linalg.norm(residual[i*problem.kp:(i+1)*problem.kp])*parameters.E/max(np.linalg.norm(state.stress),parameters.c,1.)))
        assert physical<1e-8,physical
        results.append(dict(z=z.copy(),plastic=[s.plastic_strain.copy() for s in states],stress=[s.stress.copy() for s in states],residual=float(np.max(abs(residual))),physical_constitutive_residual=physical))
    return results


def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'inputs').mkdir(exist_ok=True);cases=[]
    def check(name,fn):
        start=time.perf_counter()
        try:entry=dict(test=name,status='PASS',detail=fn())
        except Exception:entry=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        entry['seconds']=time.perf_counter()-start;cases.append(entry);print(json.dumps(entry),flush=True)
    def manufactured(d,state):
        model,epsilon=affine_model(d,state);(OUT/'inputs'/f'affine_{state}.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
        problem=DenseElastoplasticProblem(model);parent=problem.initial_state();expected=PlasticState();maximum=0.;records=[]
        for factor in model['load_steps']:
            before=parent.fingerprint();trial=problem.trial(factor,parent);assert parent.fingerprint()==before
            p=problem.bindings[0][2]
            if state=='plane_stress':stress,ezz=oracle_plane_stress(epsilon*factor,p,expected);full=np.zeros((3,3));full[:2,:2]=epsilon*factor;full[2,2]=ezz
            else:
                full=np.zeros((3,3));full[:d,:d]=epsilon*factor;stress=oracle(p.elastic.stress(full-expected.plastic_strain),p)
            assert stress is not None;ep=full-compliance(stress,p)
            candidate=trial.candidate.plastic_states[0]
            error=float(np.linalg.norm(candidate.stress-stress)/max(np.linalg.norm(stress),1.))
            assert error<1e-6,error;np.testing.assert_allclose(candidate.plastic_strain,ep,atol=1e-8,rtol=1e-6)
            maximum=max(maximum,error);parent=problem.commit(parent,trial);expected=PlasticState(full,ep,stress,step=expected.step+1)
            records.append(trial.report)
        # Standard fields() must include the plastic source automatically.
        regions=problem.export_regions(parent);u,t=problem.boundary_fields(parent)
        uv,sv,reports=fields([[.5]*d],regions[0]['mesh'],regions[0]['mat'],u[0],t[0])
        assert reports[0]['converged'];np.testing.assert_allclose(sv[0],parent.plastic_states[0].stress,atol=1e-6,rtol=1e-6)
        return dict(maximum_relative_manufactured_stress_error=maximum,steps=records,assembly_seconds=problem.assembly_seconds)
    def volume_comparison(d,state,mixed=False):
        model=mixed_model(state) if mixed else affine_model(d,state)[0]
        model['load_steps']=[.25,.6,1.]
        name=('mixed_' if mixed else 'volume_')+state
        (OUT/'inputs'/f'{name}.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
        problem=DenseElastoplasticProblem(model);Q,R,statistics=volume_operators(problem)
        assert statistics['Q_relative_difference']<1e-8 and statistics['R_relative_difference']<1e-6,statistics
        reference=independent_path(problem,model['load_steps'],Q,R);parent=problem.initial_state();maximum=0.
        for factor,ref in zip(model['load_steps'],reference):
            trial=problem.trial(factor,parent);parent=problem.commit(parent,trial)
            displacement=float(np.max(abs(parent.boundary_unknown-ref['z'])))
            assert displacement<1e-8,displacement
            for actual,stress,plastic in zip(parent.plastic_states,ref['stress'],ref['plastic']):
                error=float(np.linalg.norm(actual.stress-stress)/max(np.linalg.norm(stress),1.));assert error<1e-6,error
                np.testing.assert_allclose(actual.plastic_strain,plastic,atol=1e-8,rtol=1e-6);maximum=max(maximum,error)
        u,t=problem.boundary_fields(parent)
        for a,i,b,j in problem.pairs:
            np.testing.assert_array_equal(u[a][i],u[b][j]);np.testing.assert_array_equal(t[a][i],-t[b][j])
        return dict(operator=statistics,maximum_relative_stress_difference=maximum,interface_field_nodes=len(problem.pairs),
                    maximum_reference_physical_constitutive_residual=max(r['physical_constitutive_residual'] for r in reference))
    def elastic_limit():
        maximum=0.
        for state in ['plane_strain','plane_stress']:
            model,_=affine_model(2,state,cohesion=1e6);model['load_steps']=[1.]
            rp,up,tp,report=solve_model(model);assert report['converged'],report
            elastic=copy.deepcopy(model);elastic['regions'][0]['material']['model']='elastic';elastic['regions'][0].pop('plastic_support')
            elastic['linear_solver']=dict(rtol=1e-11)
            _,ue,te,report_e=solve_model(elastic);assert report_e['converged']
            for a,b in zip(up+tp,ue+te):np.testing.assert_allclose(a,b,atol=1e-7,rtol=1e-7)
            maximum=max(maximum,max(float(np.max(abs(a-b))) for a,b in zip(up+tp,ue+te)))
            np.testing.assert_array_equal(rp[0]['plastic_states'][0].plastic_strain,0.)
        return dict(maximum_boundary_difference=maximum)
    def lifecycle_io():
        model,_=affine_model(2,'plane_strain');model['load_steps']=[.25,.5,.75]
        problem=DenseElastoplasticProblem(model);parent=problem.initial_state();first=problem.trial(.25,parent)
        assert parent.factor==0.;accepted=problem.commit(parent,first)
        restored=problem.restore(json.loads(json.dumps(accepted.to_dict())));assert restored.fingerprint()==accepted.fingerprint()
        a=problem.trial(.5,accepted);b=problem.trial(.5,restored)
        assert a.candidate.fingerprint()==b.candidate.fingerprint()
        try:problem.commit(accepted,first)
        except ValueError:pass
        else:raise AssertionError('Stale coupled trial accepted.')
        corrupt=accepted.to_dict();corrupt['boundary_unknown'][0]+=.001
        try:problem.restore(corrupt)
        except ValueError:pass
        else:raise AssertionError('Corrupt accepted history restored.')
        # A nonuniform mixed-material shear/compression load needs more than
        # one Newton step. Exercise the public iteration limit and rollback.
        constrained=mixed_model('plane_strain');constrained['nonlinear']=dict(maxiter=1)
        for bc in constrained['regions'][1]['boundary_conditions']:
            if bc['type']==['u','t'] and bc['values'][0]!=0:
                bc['type']=['u','u'];bc['values'][1]=.01
        failure_problem=DenseElastoplasticProblem(constrained)
        old=failure_problem.initial_state();fingerprint=old.fingerprint()
        try:failure_problem.trial(1.,old)
        except NonlinearError as failure:assert failure.code=='NONLINEAR_LIMIT',failure.code
        else:raise AssertionError('Iteration-limited nonlinear trial accepted.')
        assert old.fingerprint()==fingerprint
        output=OUT/'io_roundtrip';output.mkdir(exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()):assert save(model,output)==0
        with np.load(output/'solution.npz',allow_pickle=False) as data:
            assert int(data['region_0_plastic_source_count'])==1
            assert float(data['load_factor'])==.75
            problem.restore(json.loads(str(data['plastic_history_json'])))
            expected_u=data['region_0_interior_u'].copy();expected_s=data['region_0_interior_stress'].copy()
        pts=output/'points.csv';np.savetxt(pts,[[.5,.5]],delimiter=',',header='x,y',comments='')
        result=subprocess.run([sys.executable,str(ROOT/'evaluate_fields.py'),str(output/'solution.npz'),str(pts),'--out',str(output/'reevaluated')],capture_output=True,text=True,encoding='utf-8')
        assert result.returncode==0,(result.stdout,result.stderr)
        with np.load(output/'reevaluated/fields.npz',allow_pickle=False) as data:
            np.testing.assert_allclose(data['u'],expected_u,atol=1e-12);np.testing.assert_allclose(data['stress'],expected_s,atol=1e-8)
        return 'trial/commit/stale/checksum/failure rollback and NPZ/CLI source reconstruction passed'
    def invalid_inputs():
        model,_=affine_model(2,'plane_strain')
        variants=[]
        m=copy.deepcopy(model);m['regions'][0]['plastic_support'][0]['vertices']=[[0,0],[.5,0],[.5,1],[0,1]];variants.append(m)
        m=copy.deepcopy(model);m['regions'][0]['plastic_support'][0]['vertices']=[[0,0],[2,0],[2,1],[0,1]];variants.append(m)
        m=copy.deepcopy(model);m['regions'][0]['plastic_support'][0]['degree']=1;variants.append(m)
        m=copy.deepcopy(model);m['solver']['backend']='fmm';variants.append(m)
        for bad in variants:
            try:DenseElastoplasticProblem(bad)
            except ValueError:continue
            raise AssertionError('Unsupported/inconsistent fixed support input accepted.')
        m=copy.deepcopy(model);m['nonlinear']=dict(max_unknowns=1)
        try:DenseElastoplasticProblem(m)
        except MemoryError:pass
        else:raise AssertionError('Dense coupled unknown guard bypassed.')
        return 'incomplete/cross-material/higher-degree/FMM plastic requests explicitly rejected'
    def gravity_and_saved_factor():
        model=column_model(2,'plane_strain');spec=model['regions'][0]
        spec['material'].update(model='mohr_coulomb',c=1e6,phi_deg=0.,psi_deg=0.)
        spec['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,1],[0,1]])];model['load_steps']=[.5]
        rp,up,tp,report=solve_model(model);assert report['converged'],report
        elastic=copy.deepcopy(model);elastic['regions'][0]['material']['model']='elastic'
        elastic['regions'][0]['material']['gamma']*=.5;elastic['regions'][0].pop('plastic_support');elastic['linear_solver']=dict(rtol=1e-11)
        re,ue,te,check=solve_model(elastic);assert check['converged']
        for a,b in zip(up+tp,ue+te):np.testing.assert_allclose(a,b,atol=1e-7,rtol=1e-7)
        assert rp[0]['mat'].gamma==10.
        folder=OUT/'gravity_io';folder.mkdir(exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()):assert save(model,folder)==0
        with np.load(folder/'solution.npz',allow_pickle=False) as data:
            stress=data['region_0_interior_stress'].copy();assert float(data['load_factor'])==.5
        points=folder/'points.csv';np.savetxt(points,spec['interior_points'],delimiter=',',header='x,y',comments='')
        call=subprocess.run([sys.executable,str(ROOT/'evaluate_fields.py'),str(folder/'solution.npz'),str(points),'--out',str(folder/'reevaluated')],capture_output=True,text=True,encoding='utf-8')
        assert call.returncode==0,(call.stdout,call.stderr)
        with np.load(folder/'reevaluated/fields.npz',allow_pickle=False) as data:np.testing.assert_allclose(data['stress'],stress,atol=1e-8)
        return 'elastic gravity degeneration and NPZ gamma*accepted_factor reevaluation agree'
    with threadpool_limits(limits=1):
        for state in ['plane_strain','plane_stress']:
            check('uniform incremental '+state,lambda s=state:manufactured(2,s))
            check('independent volume coupled '+state,lambda s=state:volume_comparison(2,s))
            check('mixed elastic/MC volume '+state,lambda s=state:volume_comparison(2,s,True))
        if '--quick' not in sys.argv:
            check('uniform incremental 3D',lambda:manufactured(3,'three_dimensional'))
            check('independent volume coupled 3D',lambda:volume_comparison(3,'three_dimensional'))
        check('elastic degeneration',elastic_limit)
        check('global history and saved field state',lifecycle_io)
        check('gravity and accepted output factor',gravity_and_saved_factor)
        check('unsupported/input guards',invalid_inputs)
        pools=threadpool_info()
    report=dict(phase='P4',scope='quick 2D only' if '--quick' in sys.argv else 'complete P4',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'elasticbem').glob('*.py'))},
                environment=dict(python=sys.version,platform=platform.platform(),blas=pools),process_peak_working_set_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__':raise SystemExit(main())
