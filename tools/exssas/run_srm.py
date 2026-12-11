"""Gravity/surcharge at Fs=1, then strength reduction at unchanged full load.

The interval remains a convergence estimate requiring spatial validation.
Numerical failure is never used as a collapse witness or an analytical upper.
"""
import argparse,json,math,time
from pathlib import Path
from run_plastic import continuum_model,advance_path,interval_estimate
from exssas_ground import read_ground,free_face_bounds,write_json
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.strength_transition import prepare
from elasticbem.elastoplastic import NonlinearError
from elasticbem.precision import json_safe


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--baseline',type=Path,help='Complete Fs=1 run folder; exact signature and physical checks are mandatory')
    p.add_argument('--spacing',type=float,default=3);p.add_argument('--cell-area',type=float,default=40);p.add_argument('--cohesionless-cell-area',type=float,default=2)
    p.add_argument('--surface-layer',nargs='+',type=int,default=[5]);p.add_argument('--surface-depth',type=float,default=.1);p.add_argument('--surface-area',type=float,default=.005)
    p.add_argument('--surface-spacing',type=float)
    p.add_argument('--max-unknowns',type=int,default=8000);p.add_argument('--memory-mb',type=float,default=4096)
    p.add_argument('--young',type=float,default=10000);p.add_argument('--poisson',type=float,default=.3);p.add_argument('--flow',choices=['direct','davis'],default='direct')
    p.add_argument('--step',type=float,default=.05);p.add_argument('--tolerance',type=float,default=.005);a=p.parse_args()
    if not math.isfinite(a.step) or a.step<=0 or not math.isfinite(a.tolerance) or a.tolerance<=0:raise ValueError('Positive finite search step and tolerance required')
    a.out.mkdir(parents=True,exist_ok=False);ground=read_ground(a.workbook);start=time.perf_counter()
    key='davis_zero_psi_fs_upper_limit' if a.flow=='davis' else 'static_fs_upper_limit'
    upper=min((b[key] for b in free_face_bounds(ground)),default=None)
    if upper is None or upper<1-1e-10:raise ValueError('An eligible upper bound at or above the Fs=1 baseline is required')
    options=dict(young=a.young,poisson=a.poisson,spacing=a.spacing,cell_area=a.cell_area,cohesionless_area=a.cohesionless_cell_area,
                 surface_band=dict(layers=a.surface_layer,depth=a.surface_depth,area=a.surface_area),max_unknowns=a.max_unknowns,memory_mb=a.memory_mb,flow=a.flow,surface_spacing=a.surface_spacing)
    model=continuum_model(ground,factor=1.,**options);write_json(a.out/'model.json',model)
    report=dict(status='ASSEMBLY_IN_PROGRESS',global_safety_factor=None,safety_factor_estimate=None,strength_factor=1.,
                flow_model=a.flow,source_sha256=ground['source']['sha256'],steps=[],strength_path=[],numerical_rejections=[],
                strength_protocol='Complete gravity/water and surcharge at Fs=1; then weaken c and tan(phi) at fixed full load with retained plastic history.',
                elastic_assumptions=dict(E_kPa=a.young,nu=a.poisson,original_psi_deg=0))
    def save():
        report['seconds']=time.perf_counter()-start
        (a.out/'result.json').write_text(json.dumps(json_safe(report),indent=2),encoding='utf8')
    def progress(fs):
        return lambda values:(a.out/'progress.json').write_text(json.dumps(dict(strength_factor=fs,**values),indent=2),encoding='utf8')
    try:
        problem=PrescribedPlasticProblem(model);problem.progress_callback=progress(1.)
        print('Assembled Fs=1 in',problem.assembly_seconds,'seconds',flush=True)
        if a.baseline:
            previous=json.loads((a.baseline/'result.json').read_text(encoding='utf-8-sig'))
            if previous.get('source_sha256')!=ground['source']['sha256'] or previous.get('strength_factor')!=1.:
                raise ValueError('Baseline source or strength factor does not match')
            state=problem.restore(previous['accepted_state'])
            if state.factor!=2:raise ValueError('Baseline must include full gravity, water and surcharge')
            report['steps']=previous.get('steps',[])
        else:
            state=problem.initial_state()
            def accepted(current,trial):
                report['steps'].append(trial.report);report.update(status='BASELINE_LOAD_PATH_IN_PROGRESS',last_accepted_factor=current.factor,accepted_state=current.to_dict());save()
                print('Accepted baseline load',current.factor,flush=True)
            def rejected(target,error,parent):
                report['numerical_rejections'].append(dict(stage='baseline',path_factor=target,error_code=getattr(error,'code',type(error).__name__),detail=getattr(error,'report',{})));save()
            state=advance_path(problem,state,model['load_steps'],on_accept=accepted,on_reject=rejected)
        passing=1.;report.update(status='BASELINE_COMPLETE',last_accepted_factor=2.,accepted_state=state.to_dict());save()
        proposed=passing+a.step
        while interval_estimate(ground,passing,a.tolerance,a.flow) is None:
            target=min(proposed,upper-a.tolerance/2)
            if target<=passing:raise ValueError('No positive strength increment remains inside the analytical upper')
            target_model=continuum_model(ground,factor=target,**options)
            try:
                candidate,parent,transition=prepare(problem,state,target_model);candidate.progress_callback=progress(target)
                trial=candidate.trial(2.,parent);accepted=candidate.commit(parent,trial)
            except Exception as error:
                report['numerical_rejections'].append(dict(stage='strength',from_fs=passing,to_fs=target,error_code=getattr(error,'code',type(error).__name__),detail=getattr(error,'report',{})));save()
                if not isinstance(error,NonlinearError) or error.code not in ['LINE_SEARCH_UNRESOLVED','NONLINEAR_LIMIT'] or target-passing<=.001:raise
                proposed=(passing+target)/2;continue
            problem,state,model=candidate,accepted,target_model;passing=target
            report['strength_path'].append(dict(fs=passing,transition=transition,trial=trial.report))
            report.update(status='STRENGTH_PATH_IN_PROGRESS',strength_factor=passing,accepted_state=state.to_dict())
            write_json(a.out/'model.json',model);save();print('Accepted strength Fs',passing,flush=True);proposed=passing+a.step
        estimate=interval_estimate(ground,passing,a.tolerance,a.flow)
        report.update(status='CONVERGED_SRM_ESTIMATE',safety_factor_interval=estimate,safety_factor_estimate=estimate['estimate'])
    except Exception as error:
        report.update(status='UNRESOLVED_STRENGTH_PATH',error_code=getattr(error,'code',type(error).__name__),error=str(error),detail=getattr(error,'report',{}),global_safety_factor=None,safety_factor_estimate=None)
    save();print(report['status'],flush=True)


if __name__=='__main__':main()
