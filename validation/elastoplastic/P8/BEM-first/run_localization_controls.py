"""Virgin BEM control paths with explicit fixed-strength material parameters."""
import argparse
import copy
import time
import numpy as np
from threadpoolctl import threadpool_limits
from localization_diagnostics import HERE,OUT,read,write,digest
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.strength_reduction import SRMState,SRMFrame


def archived_path(signature,frames):
    return SRMState('fixed-material-control:'+signature,tuple(SRMFrame(1.,'initial' if i==0 else 'gravity',f) for i,f in enumerate(frames))).to_dict()


def run(kind,legacy=False,repeat=False):
    base=HERE/('B1/Case3_actual_stop085' if legacy else 'refinement/Case3-corrected-L5')
    model=copy.deepcopy(read(base/'input.json'));m=model['regions'][0]['material'];F=.7
    m['c']/=F;m['phi_deg']=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F)))
    if kind=='related':m['psi_deg']=m['phi_deg']
    folder=OUT/'L2'/kind
    if kind=='multiplier':folder=OUT/'L3/Case3'
    if legacy:folder=OUT/'L3'/('legacy-'+kind)
    if repeat:folder=folder.with_name(folder.name+'-physical-multipliers')
    folder.mkdir(parents=True,exist_ok=False);write(folder/'input.json',model)
    start=time.perf_counter()
    if kind=='multiplier':
        from multiplier_trial import MultiplierProblem
        problem=MultiplierProblem(model)
    else:problem=benchmark_problem(model)
    state=problem.initial_state();frames=[state];reports=[];failure=None
    path=[.1,.25,.5,.75,.8,.85] if legacy else [.1,.25,.5,.75,1.]
    for g in path:
        before=state.fingerprint()
        try:
            trial=problem.trial(g,state);state=problem.commit(state,trial)
            frames.append(state);reports.append(trial.report)
            write(folder/'frames.json',dict(version=1,frames=[f.to_dict() for f in frames]))
            write(folder/'accepted.json',archived_path(problem.signature,frames))
            write(folder/'physical.json',reports)
            print(kind,g,'ACCEPTED',flush=True)
        except Exception as exc:
            assert state.fingerprint()==before
            failure=dict(gravity=g,code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True)
            break
    write(folder/'report.json',dict(status='ACCEPTED_PATH' if failure is None else 'UNDETERMINED',failure=failure,accepted=len(reports),
          seconds=time.perf_counter()-start,input_hash=digest(base/'input.json'),fixed_original_strength_factor=F,
          material_control=kind,Fs=None,physical_reports=reports))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('kind',choices=['original','related','multiplier']);p.add_argument('--legacy',action='store_true');p.add_argument('--repeat',action='store_true');args=p.parse_args()
    with threadpool_limits(1):run(args.kind,args.legacy,args.repeat)
