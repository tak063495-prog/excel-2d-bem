"""B0 all-case BEM SRM trials with unchanged gates and bounded case time."""
import argparse,collections,hashlib,json,os,platform,subprocess,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4]
SOURCE=Path(os.environ.get('P8_SOURCE_ROOT',str(REPO))).resolve()
sys.path.insert(0,str(SOURCE/'source/elastic_bem_unified'))
import numpy as np
import psutil
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.elastoplastic import NonlinearError
from elasticbem.benchmarks import slope_case
from elasticbem.benchmark_boundary import support_aligned_boundary


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('case',choices=['Case1','Case2','Case4']);parser.add_argument('--budget-seconds',type=float,default=1200.);parser.add_argument('--out',type=Path,required=True);parser.add_argument('--align-supports',action='store_true');parser.add_argument('--boundary-h',type=float,default=1.);args=parser.parse_args()
    if not np.isfinite(args.budget_seconds) or args.budget_seconds<=0:parser.error('Positive finite case budget required.')
    out=args.out;out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();steps=[];calls=[];state=None;restored=0;requested=None;last=None;peak=0
    def write(name,data):(out/name).write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8',newline='\n')
    original=REPO/'validation/elastoplastic/P8/probes/srm_cases'/f'{args.case}_h1_g3_support4_result.json';data=json.loads(original.read_text(encoding='utf-8'));model=json.loads(original.with_name(original.name.replace('_result','_input')).read_text(encoding='utf-8'));model['nonlinear'].update(point_workers=1,max_unknowns=10000)
    if args.align_supports:
        manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'));model=support_aligned_boundary(slope_case(manifest,args.case,boundary_h=1000000.,boundary_grading=1.,support_h=4.),args.boundary_h,3.);model['nonlinear'].update(point_workers=1,max_unknowns=10000)
    write('input.json',model);write('parent.json',data['accepted']);write('provenance.json',dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=SOURCE,text=True).strip(),source_hashes={str(p.relative_to(SOURCE)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (SOURCE/'source/elastic_bem_unified/elasticbem').glob('*.py')},driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),parent_LF_sha256=hashlib.sha256(original.read_bytes().replace(b'\r\n',b'\n')).hexdigest(),budget_seconds=args.budget_seconds,blas_threads=1,point_workers=1,python=platform.python_version(),arguments=vars(args)|dict(out=str(args.out))))
    with threadpool_limits(1):
        try:
            solver=StrengthReduction(model,data['initial_strength_factor']);p=solver.problem
            if args.align_supports:
                state=solver.initial_state()
                for old in data['accepted']['frames'][1:]:
                    if old['kind']!='gravity':raise ValueError('Baseline replay expects gravity-only prefix.')
                    load=old['coupled']['factors'][-1];t=solver.trial_gravity(load,state);state=solver.commit(state,t);write('accepted.json',state.to_dict());print(json.dumps(dict(stage='replayed_gravity',case=args.case,load=load,checks=t.report)),flush=True)
            else:state=solver.restore(data['accepted'])
            restored=len(state.frames);write('accepted.json',state.to_dict());print(json.dumps(dict(stage='restored' if not args.align_supports else 'replayed_new_boundary',case=args.case,F=state.current.strength_factor,gravity=state.current.coupled.factor,frames=restored,seconds=time.perf_counter()-start,DOF=p.n,points=p.m)),flush=True)
            original_residual=p.reduced_residual
            def residual(vector,factor,parent,rtol=1e-13,jacobian=False):
                nonlocal last,peak
                if time.perf_counter()-start>args.budget_seconds:raise NonlinearError('CASE_BUDGET_UNDETERMINED','BEM case budget exhausted; no Fs conclusion.')
                packet=original_residual(vector,factor,parent,rtol,jacobian);r,trials=packet[:2];peak=max(peak,psutil.Process().memory_info().rss)
                row=dict(F=requested,jacobian=jacobian,residual_infinity=float(max(abs(r))),residual_l2=float(np.linalg.norm(r)),seconds=time.perf_counter()-start)
                if jacobian:
                    singular=np.linalg.svd(packet[3],compute_uv=False)
                    row.update(branches=dict(collections.Counter(t.report['branch'] for t in trials)),minimum_singular_value=float(singular[-1]),condition_number=float(singular[0]/max(singular[-1],np.finfo(float).tiny)),maximum_multiplier=float(max(np.max(t.multipliers) for t in trials)),minimum_normalized_principal_gap=float(min(np.min(abs(np.diff(t.report['principal_trial'])))/max(1.,np.max(np.abs(t.report['principal_trial']))) for t in trials)))
                    last=np.array(vector,copy=True);np.save(out/'last_jacobian_iterate.npy',last);write('last_parent.json',state.to_dict());print(json.dumps(dict(stage='Newton',case=args.case,**row)),flush=True)
                elif last is not None:row['distance_from_current_iterate']=float(np.linalg.norm(vector-last))
                calls.append(row);return packet
            p.reduced_residual=residual
            requests={'Case1':[.5,.6,.65,.67],'Case2':[.8,1.,1.1,1.2],'Case4':[1.2,1.5,1.8,2.,2.1]}[args.case]
            increments={'Case1':.025,'Case2':.05,'Case4':.1}
            while True:
                requested=float(requests.pop(0) if requests else state.current.strength_factor+increments[args.case]);before=state.fingerprint();trial=solver.trial_strength(requested,state);state=solver.commit(state,trial);steps.append(trial.report);write('accepted.json',state.to_dict());write('residual_trace.json',calls);print(json.dumps(dict(stage='accepted',case=args.case,F=requested,report=trial.report)),flush=True)
                if time.perf_counter()-start>args.budget_seconds:raise NonlinearError('CASE_BUDGET_UNDETERMINED','BEM case budget exhausted after a certified root; no limit identified.')
        except Exception as exc:
            result=dict(status='UNDETERMINED',requested_strength=requested,error_code=getattr(exc,'code',type(exc).__name__),error=str(exc),failure_detail=getattr(exc,'report',{}),traceback=traceback.format_exc(),Fs=None)
            if state is not None:result.update(last_accepted_F=state.current.strength_factor,parent_preserved=(requested is None or state.fingerprint()==locals().get('before',state.fingerprint())))
    result.update(case=args.case,steps=steps,restored_frames=restored,new_accepted_frames=len(steps),seconds=time.perf_counter()-start,peak_observed_rss_bytes=peak,classification='First unresolved BEM trial or budget stop; not collapse, not Fs, not a bracket' if result['error_code'] in ['LINE_SEARCH_UNRESOLVED','PHYSICAL_RESIDUAL_UNMET','NONLINEAR_LIMIT','CASE_BUDGET_UNDETERMINED'] else 'DRIVER_OR_UNEXPECTED_ERROR; no BEM failure inference',phase_gate='UNMET')
    write('residual_trace.json',calls);write('report.json',result);print(json.dumps({k:v for k,v in result.items() if k!='steps'}),flush=True)
    return 0 if result['error_code'] in ['LINE_SEARCH_UNRESOLVED','PHYSICAL_RESIDUAL_UNMET','NONLINEAR_LIMIT','CASE_BUDGET_UNDETERMINED'] else 1


if __name__=='__main__':raise SystemExit(main())
