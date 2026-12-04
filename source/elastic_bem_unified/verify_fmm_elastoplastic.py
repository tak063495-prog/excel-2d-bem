"""P7 coupled histories and measured complete solves, including certification.

Four mesh/support levels and 1/5/20/100 percent MC volume are requested by
the validation plan. Actual yielded volume and far interactions are recorded;
an all-near case is never described as accelerated. No auto switch is trained.
"""
import copy,json,os,platform,subprocess,sys,time,traceback
from types import SimpleNamespace
from pathlib import Path
import numpy as np
import psutil
from threadpoolctl import threadpool_limits,threadpool_info
from scipy.sparse.linalg import LinearOperator
from elasticbem import solve_model
from elasticbem.adaptive_problem import AdaptiveProblem
from elasticbem.elastoplastic import DenseElastoplasticProblem,NonlinearError
from elasticbem.fmm_elastoplastic import FMMElastoplasticProblem
from verify_elastoplastic import affine_model,mixed_model
from generate_examples import two_material_model,region

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P7'


class DirectReference(AdaptiveProblem):
    # P6's verified basis assembly, with a fresh full P2 final certification
    # rather than the P6 analytic/sample path. Same physical gates as P7.
    def certify(self,state):return DenseElastoplasticProblem.certify(self,state)
    _certify_source_displacement=DenseElastoplasticProblem._certify_source_displacement
    _certify_source_stress=DenseElastoplasticProblem._certify_source_stress


def fixed_model(n,fraction):
    if fraction==1.:
        model,_=affine_model(2,'plane_strain');spec,faces=region('block',2,n)
        spec['material'].update(model='mohr_coulomb',c=10.,phi_deg=5.,psi_deg=0.)
        from elasticbem import Mesh
        mesh=Mesh(spec['vertices'],spec['elements'],2,2)
        epsilon=np.array([[-.002,.006],[.006,-.002]])
        spec['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*(e+1)]@epsilon.T).tolist()) for e in range(mesh.ne)]
        model['regions']=[spec]
    else:
        model=two_material_model(2,'plane_strain',n=n);cut=2*fraction
        for k,spec in enumerate(model['regions']):
            v=np.array(spec['vertices']);v[:,0]=v[:,0]*cut if k==0 else cut+(v[:,0]-1)*(2-cut)
            spec['vertices']=v.tolist();spec['boundary_conditions']=[]
            if k==0:spec['material'].update(model='mohr_coulomb',c=10.,phi_deg=5.,psi_deg=0.)
            for e,ids in enumerate(spec['elements']):
                coords=v[ids]
                if np.all(coords[:,0]==0):kind=['u','u'];value=[0.,0.]
                elif np.all(coords[:,0]==2):kind=['u','t'];value=[-.002,0.]
                elif np.all(coords[:,1]==0) or np.all(coords[:,1]==1):kind=['t','u'];value=[0.,0.]
                else:continue
                spec['boundary_conditions'].append(dict(elements=[e],type=kind,values=value))
    for spec in model['regions']:
        if spec['material'].get('model')!='mohr_coulomb':continue
        v=np.array(spec['vertices']);lo=v.min(axis=0);hi=v.max(axis=0);cells=[]
        for i in range(n):
            for j in range(n):
                a=lo+(hi-lo)*np.array([i,j])/n;b=lo+(hi-lo)*np.array([i+1,j+1])/n
                cells.append(dict(vertices=[[a[0],a[1]],[b[0],a[1]],[b[0],b[1]],[a[0],b[1]]]))
        spec['plastic_support']=cells
    model.update(load_steps=[.25,.5,1.,.6],solver=dict(backend='dense'),
                 nonlinear=dict(method='reduced_lu'),integration=dict(boundary_order=20,self_order=96))
    return model


def execute(model,fmm=False):
    model=copy.deepcopy(model)
    if fmm:
        model['solver'].update(backend='fmm',p=8,theta=.35,leaf=4)
        model['nonlinear']['method']='reduced_fmm';model['plastic_fmm']=dict(leaf=1,theta=.18)
    start=time.perf_counter();problem=FMMElastoplasticProblem(model) if fmm else DirectReference(model)
    setup=time.perf_counter()-start;parent=problem.initial_state();states=[];steps=[]
    solve_start=time.perf_counter()
    for f in model['load_steps']:
        before=parent.fingerprint();trial=problem.trial(f,parent);assert parent.fingerprint()==before
        parent=problem.commit(parent,trial);states.append(parent);steps.append(trial.report)
    solve_seconds=time.perf_counter()-solve_start
    # Actual archive write is included in total time; every repetition gets an
    # independent file. Stages are measured without calling save() to re-solve.
    io_start=time.perf_counter();folder=OUT/'performance_artifacts';folder.mkdir(exist_ok=True)
    np.savez_compressed(folder/('last_fmm.npz' if fmm else 'last_dense.npz'),
                        boundary=parent.boundary_unknown,history_json=json.dumps(parent.to_dict()))
    io_seconds=time.perf_counter()-io_start
    yielded=sum(cell.measure for state,(_,cell,p) in zip(parent.plastic_states,problem.bindings) if state.equivalent_plastic_strain>1e-12)
    volume=sum(__import__('elasticbem.gravity',fromlist=['measure']).measure(r['mesh']) for r in problem.regions)
    row=dict(total_seconds=time.perf_counter()-start,setup_seconds=setup,solve_and_direct_certification_seconds=solve_seconds,
             io_seconds=io_seconds,boundary_dof=problem.n,plastic_points=problem.m,plastic_unknowns=problem.np,
             actual_yielded_volume_fraction=yielded/volume,steps=steps,
             process_peak_RSS_MB=psutil.Process().memory_info().peak_wset/1024**2 if sys.platform=='win32' else psutil.Process().memory_info().rss/1024**2,
             peak_scope='process high-water mark; includes earlier cases in this process')
    if fmm:
        row.update(boundary=[r['op'].stats() for r in problem.regions],
                   sources=[dict(u=u.stats(),strain=e.stats()) for k,ids,u,e in problem.source_actions],explicit_L_MB=problem.L.nbytes/1024**2,
                   fixed_linear_actions=all(isinstance(v,LinearOperator) for v in (problem.A,problem.Q,problem.R)))
    return row,states,problem


def isolated(model,fmm,token):
    folder=OUT/'performance_artifacts';folder.mkdir(parents=True,exist_ok=True)
    input_path=folder/f'{token}_input.json';output=folder/f'{token}_result.json'
    input_path.write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    start=time.perf_counter()
    result=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--child',str(input_path),'fmm' if fmm else 'dense',str(output)],
                          env=env,capture_output=True,text=True)
    elapsed=time.perf_counter()-start
    if result.returncode:raise AssertionError(result.stdout+result.stderr)
    data=json.loads(output.read_text(encoding='utf-8'));row=data['measurement']
    row['process_wall_seconds']=elapsed;row['peak_scope']='isolated child process, including imports; no earlier benchmark cases'
    states=[SimpleNamespace(boundary_unknown=np.array(s['boundary_unknown']),
              plastic_states=[SimpleNamespace(stress=np.array(p['stress']),plastic_strain=np.array(p['plastic_strain'])) for p in s['plastic_states']]) for s in data['states']]
    return row,states


def comparison(n,fraction,repeats=3):
    model=fixed_model(n,fraction);name=f'n{n}_fraction{fraction:g}'
    (OUT/'inputs').mkdir(exist_ok=True);(OUT/'inputs'/f'{name}.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
    rows=[]
    # Real warmup for each complete solver, then three measured solves. No
    # matrix/source caches are shared between solvers or repetitions.
    for iteration in range(repeats+1):
        dense,reference=isolated(model,False,f'{name}_repeat{iteration}_dense')
        fmm,actual=isolated(model,True,f'{name}_repeat{iteration}_fmm')
        errors=dict(boundary=0.,stress=0.,plastic_strain=0.)
        for a,b in zip(actual,reference):
            errors['boundary']=max(errors['boundary'],float(np.linalg.norm(a.boundary_unknown-b.boundary_unknown)/max(np.linalg.norm(b.boundary_unknown),1e-12)))
            for aa,bb in zip(a.plastic_states,b.plastic_states):
                errors['stress']=max(errors['stress'],float(np.linalg.norm(aa.stress-bb.stress)/max(np.linalg.norm(bb.stress),1.)))
                errors['plastic_strain']=max(errors['plastic_strain'],float(np.linalg.norm(aa.plastic_strain-bb.plastic_strain)/max(np.linalg.norm(bb.plastic_strain),1e-12)))
        assert max(errors.values())<1e-6,errors
        assert abs(fmm['actual_yielded_volume_fraction']-fraction)<1e-10,(fmm['actual_yielded_volume_fraction'],fraction)
        assert fmm['fixed_linear_actions']
        rows.append(dict(warmup=iteration==0,dense=dense,fmm=fmm,errors=errors))
        print(json.dumps(dict(progress=name,iteration=iteration,total_repetitions=repeats+1,dense_seconds=dense['total_seconds'],fmm_seconds=fmm['total_seconds'])),flush=True)
    md=float(np.median([r['dense']['process_wall_seconds'] for r in rows[1:]]));mf=float(np.median([r['fmm']['process_wall_seconds'] for r in rows[1:]]))
    return dict(level=n,target_plastic_fraction=fraction,median_dense_seconds=md,median_fmm_seconds=mf,
                dense_over_fmm_speed_ratio=md/mf,automatic_selection=False,repetitions=rows)


def main():
    if '--child' in sys.argv:
        i=sys.argv.index('--child');model=json.loads(Path(sys.argv[i+1]).read_text(encoding='utf-8'))
        with threadpool_limits(1):row,states,problem=execute(model,sys.argv[i+2]=='fmm')
        Path(sys.argv[i+3]).write_text(json.dumps(dict(measurement=row,states=[s.to_dict() for s in states]),allow_nan=False),encoding='utf-8',newline='\n')
        return 0
    OUT.mkdir(parents=True,exist_ok=True);cases=[];start=time.perf_counter();smoke='--smoke' in sys.argv
    with threadpool_limits(1):
        for n in ((1,) if smoke else (1,2,3,4)):
            for f in ((.2,1.) if smoke else (.01,.05,.2,1.)):
                now=time.perf_counter()
                try:row=dict(test=f'coupled performance n{n} fraction{f}',status='PASS',detail=comparison(n,f,1 if smoke else 3))
                except Exception:row=dict(test=f'coupled performance n{n} fraction{f}',status='FAIL',traceback=traceback.format_exc())
                row['seconds']=time.perf_counter()-now;cases.append(row);print(json.dumps(row),flush=True)
                (OUT/('coupled_smoke_report.json' if smoke else 'performance_report.json')).write_text(json.dumps(dict(status='RUNNING',cases=cases),indent=2),encoding='utf-8',newline='\n')
        pools=threadpool_info()
    report=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',scope='smoke only' if smoke else 'P7 4 levels x 4 yielded fractions; complete cold solves including final direct certification and archive I/O',
                cases=cases,seconds=time.perf_counter()-start,blas=pools,python=platform.python_version(),platform=platform.platform())
    (OUT/('coupled_smoke_report.json' if smoke else 'performance_report.json')).write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__':raise SystemExit(main())
