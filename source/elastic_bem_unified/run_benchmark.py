"""Run explicit P8 research cases; completion never implies phase-gate PASS."""
import argparse,hashlib,json,os,platform,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.benchmarks import cylinder_model,cylinder_reference,slope_case,strip_footing_model
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.srm_monitor import audit_srm_path
from elasticbem.srm_continuation import displacement_trial
from elasticbem.slope_benchmarks import mixed_slope_model
from elasticbem.benchmark_history import plastic_work_increment
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.precision import QuadraturePolicy
from elasticbem.precision import fields as polynomial_fields
from elasticbem.polynomial_state import triangular_state_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]

def write(path,value):path.write_text(json.dumps(value,indent=2),encoding='utf-8',newline='\n')


def coefficient_budget(value):
    value=float(value)
    if not np.isfinite(value) or not 0<value<=1e-6:
        raise argparse.ArgumentTypeError('Source coefficient budget must be finite, positive and <=1e-6 kPa.')
    return value

def cylinder_fields(p,state):
    theta=np.array([.17,.38,.77,1.11,1.39]);r,t=np.meshgrid([1.07,1.22,1.43,1.68,1.82],theta,indexing='ij');r=r.ravel();t=t.ravel()
    er=np.c_[np.cos(t),np.sin(t)];et=np.c_[-er[:,1],er[:,0]];points=r[:,None]*er
    region=p.export_regions(state)[0];u,tr=p.boundary_fields(state)
    evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=1_000_000)
    if hasattr(p,'polynomial_groups'):
        uv,sv,reports=polynomial_fields(points,region['mesh'],region['mat'],u[0],tr[0],evaluator.policy)
    else:uv,sv,reports=evaluator._constant_fields2d(points,region,u[0],tr[0])
    if not all(q['converged'] for q in reports):raise RuntimeError('Off-center field quadrature unmet.')
    spec=p.model['regions'][0]['material'];ref=cylinder_reference(r,10.*state.factor,cohesion=spec['c'],E=spec['E'],nu=spec['nu'])
    expected=np.zeros((len(r),3,3));expected[:,:2,:2]=ref['radial_stress'][:,None,None]*er[:,:,None]*er[:,None,:]+ref['hoop_stress'][:,None,None]*et[:,:,None]*et[:,None,:]
    expected[:,2,2]=ref['axial_stress'];eu=ref['radial_displacement'][:,None]*er
    return dict(points=points.tolist(),displacement=uv.tolist(),stress=sv.tolist(),expected_displacement=eu.tolist(),expected_stress=expected.tolist(),
                stress_relative_error=float(np.linalg.norm(sv-expected)/max(np.linalg.norm(expected),1.)),
                displacement_relative_error=float(np.linalg.norm(uv-eu)/max(np.linalg.norm(eu),1e-12)),plastic_radius_reference=ref['plastic_radius'],
                active_cells=sum(any(state.plastic_states[i].equivalent_plastic_strain>1e-14 for i in ids) for k,patch,ids in p.polynomial_groups) if hasattr(p,'polynomial_groups') else sum(s.equivalent_plastic_strain>1e-14 for s in state.plastic_states),
                active_state_points=sum(s.equivalent_plastic_strain>1e-14 for s in state.plastic_states))

def strip_reaction(p,state):
    mesh=p.regions[0]['mesh'];_,t=p.boundary_fields(state);s,w=mesh.regular_rule(32);force=0.;width=0.
    for e,bc in enumerate(p.model['regions'][0]['boundary_conditions']):
        if bc['type']!=['u','u'] or bc['values'][1]>=0:continue
        _,j,_=mesh.geometry(e,s);traction=mesh.shape(s)@t[0][3*e:3*(e+1)];force-=float((w*j)@traction[:,1]);width+=float(w@j)
    if width<=0:raise ValueError('No loaded rough punch boundary.')
    c=p.model['regions'][0]['material']['c']
    return dict(average_pressure=force/width,normalized_pressure=force/width/c,half_space_target=float(2+np.pi),
                target_scope='Requires domain, branch, support, boundary and mechanism convergence; target alone is not PASS.')

def main():
    a=argparse.ArgumentParser();a.add_argument('case',choices=['cylinder','strip','Case1','Case2','Case3','Case4','MixedSlope']);a.add_argument('--out',type=Path,required=True)
    a.add_argument('--boundary-h',type=float,default=.5);a.add_argument('--grading',type=float,default=3.);a.add_argument('--support-h',type=float,default=4.)
    a.add_argument('--angular',type=int,default=16);a.add_argument('--radial',type=int,default=8);a.add_argument('--initial-strength',type=float,default=1.)
    a.add_argument('--radial-grading',type=float,default=1.,help='Cylinder support radial-spacing exponent (one gives uniform spacing).')
    a.add_argument('--corner-levels',type=int,choices=range(9),default=0,help='Local support subdivisions around the Case1-4 reentrant corner.')
    a.add_argument('--strengths',type=float,nargs='*',default=[]);a.add_argument('--loads',type=float,nargs='*',default=None)
    a.add_argument('--control-region');a.add_argument('--control-point',type=float,nargs=2);a.add_argument('--control-component',type=int,choices=[0,1],default=1);a.add_argument('--displacements',type=float,nargs='*',default=[])
    a.add_argument('--workers',type=int,choices=range(1,5),default=1)
    a.add_argument('--batch-far-fields',action='store_true',help='Batch regular 2D Gauss rules during physical field certification.')
    a.add_argument('--plastic-degree',type=int,choices=[0,1,2],default=0)
    a.add_argument('--triangulate-supports',action='store_true',help='Explicit new virgin triangular partition; required for initial P1/P2 coupling.')
    a.add_argument('--source-coefficient-stress-atol',type=coefficient_budget,default=1e-8,
                   help='Explicit unit-p coefficient roundoff budget (kPa); accepted physical gates remain unchanged.')
    a.add_argument('--align-supports',action='store_true');a.add_argument('--resume',type=Path);a.add_argument('--audit',action='store_true');a.add_argument('--audit-stop-on-violation',action='store_true')
    a.add_argument('--far-width',type=float,default=8.);a.add_argument('--depth',type=float,default=4.);a.add_argument('--settlement',type=float,default=.01)
    args=a.parse_args()
    if args.corner_levels and not args.case.startswith('Case'):a.error('--corner-levels requires Case1-4.')
    if args.radial_grading!=1. and args.case!='cylinder':a.error('--radial-grading requires cylinder.')
    if args.plastic_degree and (not args.triangulate_supports or args.workers!=1):a.error('Initial P1/P2 requires --triangulate-supports and --workers 1.')
    if args.plastic_degree and args.source_coefficient_stress_atol!=1e-8:a.error('The P0 coefficient roundoff control does not apply to polynomial source integration.')
    if args.loads is None:args.loads=[] if args.resume is not None else [.1,.25,.5,.75,1.]
    if not args.loads and args.resume is None:a.error('A new benchmark path requires nonempty --loads.')
    args.out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();steps=[];accepted=None
    is_srm=args.case.startswith('Case') or args.case=='MixedSlope'
    h,g=(1000000.,1.) if args.align_supports else (args.boundary_h,args.grading)
    if args.displacements and (not is_srm or args.control_region is None or args.control_point is None):a.error('--displacements requires an SRM Case, --control-region and --control-point.')
    if args.resume is not None and not is_srm:a.error('--resume currently requires an SRM Case.')
    if (args.audit or args.audit_stop_on_violation) and not is_srm:a.error('--audit requires an SRM Case.')
    if args.case=='cylinder':model=cylinder_model(args.angular,args.radial,boundary_h=h,boundary_grading=g,radial_grading=args.radial_grading)
    elif args.case=='strip':model=strip_footing_model(far_width=args.far_width,depth=args.depth,settlement=args.settlement,boundary_h=h,boundary_grading=g,support_h=args.support_h)
    else:
        manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
        model=mixed_slope_model(manifest,args.boundary_h,args.support_h,args.grading) if args.case=='MixedSlope' else slope_case(manifest,args.case,boundary_h=h,boundary_grading=g,support_h=args.support_h)
    if args.corner_levels:
        from elasticbem.benchmarks import corner_partition
        region=model['regions'][0]
        region['plastic_support']=corner_partition(region['plastic_support'],args.corner_levels)
    if args.align_supports and args.case!='MixedSlope':model=support_aligned_boundary(model,args.boundary_h,args.grading)
    if args.triangulate_supports:model=triangular_state_model(model,args.plastic_degree)
    model['load_steps']=args.loads;model['nonlinear']['max_unknowns']=10000;model['nonlinear']['point_workers']=args.workers
    if args.batch_far_fields:model['nonlinear']['batch_far_fields']=True
    # Keep default saved inputs identical; coefficient controls are optional.
    if args.source_coefficient_stress_atol!=1e-8:model['nonlinear']['source_coefficient_stress_atol']=args.source_coefficient_stress_atol
    write(args.out/'input.json',model)
    provenance=dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                    source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},python=platform.python_version(),platform=platform.platform(),blas_threads=1)
    provenance['arguments']={key:str(value) if isinstance(value,Path) else value for key,value in vars(args).items()}
    provenance['working_directory']=str(Path.cwd())
    provenance['driver_LF_sha256']=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    write(args.out/'provenance.json',provenance)
    with threadpool_limits(1):
        try:
            if is_srm:
                resume_data=None
                if args.resume is not None:
                    raw=args.resume.read_bytes();resume_data=json.loads(raw.decode('utf-8'))
                    if not isinstance(resume_data,dict):raise ValueError('SRM checkpoint must be a JSON object.')
                    (args.out/'parent.json').write_bytes(raw)
                    provenance['resume_checkpoint']=dict(path=str(args.resume),LF_sha256=hashlib.sha256(raw.replace(b'\r\n',b'\n')).hexdigest(),
                                                        fingerprint=resume_data.get('fingerprint'),saved_copy='parent.json')
                    write(args.out/'provenance.json',provenance)
                solver=StrengthReduction(model,args.initial_strength);accepted=solver.initial_state() if args.resume is None else solver.restore(resume_data)
                if hasattr(solver.problem,'polynomial_groups'):write(args.out/'approximation.json',solver.problem.approximation_report())
                requests=[('gravity',v) for v in args.loads]+[('strength',v) for v in args.strengths]
                for kind,f in requests:
                    trial=solver.trial_gravity(f,accepted) if kind=='gravity' else solver.trial_strength(f,accepted)
                    accepted=solver.commit(accepted,trial);steps.append(trial.report);write(args.out/'accepted.json',accepted.to_dict());print(json.dumps(trial.report),flush=True)
                for displacement in args.displacements:
                    trial=displacement_trial(solver,accepted,args.control_region,args.control_point,args.control_component,displacement)
                    accepted=solver.commit(accepted,trial);steps.append(trial.report);write(args.out/'accepted.json',accepted.to_dict());print(json.dumps(trial.report),flush=True)
                details=dict(last_strength_factor=accepted.current.strength_factor,Fs=None)
                if args.audit or args.audit_stop_on_violation:
                    audit=audit_srm_path(solver,accepted,progress=lambda q:print(json.dumps(q),flush=True),stop_on_violation=args.audit_stop_on_violation)
                    write(args.out/'spatial_audit.json',audit);details['spatial_audit_status']=audit['status']
            else:
                p=benchmark_problem(model);accepted=p.initial_state()
                if hasattr(p,'polynomial_groups'):write(args.out/'approximation.json',p.approximation_report())
                print(json.dumps(dict(stage='assembled',DOF=p.n,cells=len(p.polynomial_groups) if hasattr(p,'polynomial_groups') else p.m,state_points=p.m,plastic_unknowns=p.np,seconds=time.perf_counter()-start)),flush=True)
                frames=[accepted.to_dict()];work_history=[];dissipation=0.;cells=[cell for _,cell,_ in p.bindings]
                for f in args.loads:
                    parent=accepted;trial=p.trial(f,parent);accepted=p.commit(parent,trial)
                    increment=plastic_work_increment(cells,parent.plastic_states,accepted.plastic_states);dissipation+=increment
                    frames.append(accepted.to_dict());work_history.append(dict(load_factor=f,plastic_work_increment=increment,cumulative_plastic_dissipation=dissipation))
                    write(args.out/'frames.json',dict(version=1,scope='Accepted fixed-support path, not SRM',frames=frames))
                    write(args.out/'work_history.json',dict(definition='Sum of accepted sigma_new:delta_epsilon_p times support measure',steps=work_history))
                    steps.append(trial.report);write(args.out/'accepted.json',accepted.to_dict());print(json.dumps(trial.report),flush=True)
                details=cylinder_fields(p,accepted) if args.case=='cylinder' else strip_reaction(p,accepted)
                details['cumulative_plastic_dissipation']=dissipation
            result=dict(status='COMPLETED_EQUILIBRIA_ONLY',detail=details)
        except Exception as exc:
            result=dict(status='UNDETERMINED',classification='not collapse; Fs unavailable',error_code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc())
    result.update(case=args.case,seconds=time.perf_counter()-start,steps=steps,phase_gate='PENDING; this runner does not certify P8 completion')
    write(args.out/'report.json',result);print(json.dumps({k:v for k,v in result.items() if k!='steps'}),flush=True)
    return int(result['status']=='UNDETERMINED')

if __name__=='__main__':raise SystemExit(main())
