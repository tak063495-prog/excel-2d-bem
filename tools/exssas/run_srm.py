"""Gravity/surcharge at the initial Fs, then weaken at unchanged full load.

The interval remains a convergence estimate requiring spatial validation.
Numerical failure is never used as a collapse witness or an analytical upper.
"""
import argparse,hashlib,json,math,shutil,time
from pathlib import Path
from run_plastic import SURFACE_BOUND_ROUNDOFF,continuum_model,advance_path,interval_estimate,needs_branch_review
from exssas_ground import read_ground,free_face_bounds,layer_arguments,layer_settings
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.strength_transition import prepare
from elasticbem.elastoplastic import NonlinearError
from elasticbem.precision import json_safe


def save_owned_model(directory,model):
    """Atomically update only the progress model in a newly allocated run."""
    temporary=directory/'model.json.tmp'
    temporary.write_text(json.dumps(model,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')
    temporary.replace(directory/'model.json')


def baseline_inputs(folder,expected_model,source_sha256,strength_factor):
    """Check the complete source/model before restoring any saved history.

    JSON-normalized equality permits tuples/lists and 10000 vs 10000.0;
    physical values, mesh, boundary conditions and numerical gates must match.
    The original model is retained for its exact history signature, and the
    normal restore gate checks the fingerprint and all physical residuals.
    """
    previous=json.loads((folder/'result.json').read_text(encoding='utf-8-sig'))
    model=json.loads((folder/'model.json').read_text(encoding='utf-8-sig'))
    if not previous.get('status','').startswith('CONVERGED_'):
        raise ValueError('A completed baseline run is required')
    if previous.get('source_sha256')!=source_sha256 or previous.get('strength_factor')!=strength_factor:
        raise ValueError('Baseline source or strength factor does not match')
    if model!=json_safe(expected_model):raise ValueError('Baseline model does not match the requested geometry, material, loads or solver controls')
    factors=previous.get('accepted_state',{}).get('factors',[])
    if not factors or factors[-1]!=2:raise ValueError('Baseline must include full gravity, water and surcharge')
    return model,previous


def advance_strength(start, upper, tolerance, step, attempt, *, on_reject,
                     min_step=.001, max_trials=100, checkpoint=False):
    """Try a bounded fixed-load reduction path with transactional trials.

    The caller updates the committed problem only after a successful attempt.
    Failed nonlinear trials guide step sizing, never the analytical bound.
    """
    if (not all(math.isfinite(v) and v > 0 for v in (start, upper, tolerance, step, min_step))
            or start > upper + SURFACE_BOUND_ROUNDOFF
            or not isinstance(max_trials, int) or isinstance(max_trials, bool) or max_trials < 1):
        raise ValueError("Invalid strength reduction bounds or controls")
    passing = start
    increment = step
    trials = 0
    while upper - passing > (0. if checkpoint else tolerance + SURFACE_BOUND_ROUNDOFF):
        if trials >= max_trials:
            raise RuntimeError("Strength trial budget exhausted without closing the interval")
        target = min(passing + increment, upper if checkpoint else upper - tolerance / 2)
        if target <= passing:
            raise ValueError("No representable strength increment within the analytical bound")
        trials += 1
        try:
            attempt(target)
        except NonlinearError as error:
            on_reject(passing, target, error)
            if error.code not in ("LINE_SEARCH_UNRESOLVED", "NONLINEAR_LIMIT"):
                raise
            if target - passing <= min_step * (1 + 1e-12):
                raise
            increment = max(min_step, (target - passing) / 2)
            continue
        passing = target
        increment = min(step, increment * 1.5)
    return passing


def assess_spatial(problem, state, limit, *, retained_points=()):
    """Recompute off-centre stresses at full load, retaining failed evidence."""
    if not math.isfinite(limit) or limit < 0:
        raise ValueError("Nonnegative finite spatial tolerance required")
    if state.factor != 2:
        raise ValueError("Spatial assessment requires full load")
    from audit_plastic import audit
    evidence = audit(problem, state, fractions=(.4, .75), retained_points=retained_points)
    excess = evidence['maximum_normalized_yield_excess']
    if not math.isfinite(excess) or excess < 0 or not evidence['offcentre_samples']:
        raise ValueError("Incomplete off-centre stress validation")
    return dict(evidence, limit=limit, passed=bool(excess <= limit))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--baseline',type=Path,help='Complete run at --start-fs; model, history and physical checks are mandatory')
    p.add_argument('--start-fs',type=float,default=1.,help='Initial strength factor, including values below one for a clearly recorded strengthened preload')
    p.add_argument('--spacing',type=float,default=3);p.add_argument('--cell-area',type=float,default=40);p.add_argument('--cohesionless-cell-area',type=float,default=2)
    p.add_argument('--surface-layer',nargs='*',type=int,default=[]);p.add_argument('--surface-depth',type=float,default=.1);p.add_argument('--surface-area',type=float,default=.005)
    p.add_argument('--surface-spacing',type=float)
    p.add_argument('--max-unknowns',type=int,default=8000);p.add_argument('--memory-mb',type=float,default=4096)
    p.add_argument('--young',type=float,default=10000);p.add_argument('--poisson',type=float,default=.3);p.add_argument('--flow',choices=['direct','davis'],default='direct')
    p.add_argument('--step',type=float,default=.05);p.add_argument('--tolerance',type=float,default=.005)
    p.add_argument('--min-step', type=float, default=.001, help='Smallest retry increment after a nonlinear rejection')
    p.add_argument('--max-strength-trials', type=int, default=100, help='Maximum number of accepted and rejected strength trials')
    p.add_argument('--spatial-limit', type=float, help='Withhold the estimate above this off-centre normalized yield excess')
    layer_arguments(p, plastic=True)
    p.add_argument('--stop-fs', type=float, help='Diagnostic path endpoint without a global estimate')
    p.add_argument('--levels', type=int, default=1, help='Bounded spatial refinement study (2..6 levels)')
    p.add_argument('--static-check', action='store_true',
                   help='Separate equilibrium/yield check for a dry straight frictional slope')
    p.add_argument('--adaptive-cells', action='store_true',
                   help='Bisect cells with at least half the peak yield excess and recheck earlier peaks')
    p.add_argument('--refine-ratio', type=float, default=1.5)
    p.add_argument('--mesh-fs-limit', type=float, default=.005)
    p.add_argument('--movement-limit', type=float, default=.05)
    p.add_argument('--area-limit', type=float, default=.05)
    p.add_argument('--strain-threshold', type=float, default=1e-5)
    a=p.parse_args()
    if not math.isfinite(a.strain_threshold) or a.strain_threshold <= 0:
        raise ValueError("Positive finite plastic strain threshold required")
    if a.adaptive_cells and a.levels == 1:
        p.error("--adaptive-cells requires --levels 2..6 and --spatial-limit")
    static = None
    if a.static_check:
        if a.levels < 2 or a.flow != "direct":
            p.error("--static-check requires a direct-flow refinement study")
        from static_admissibility import check_static
        static = check_static(read_ground(a.workbook), a.tolerance)
    if a.levels != 1:
        from spatial_study import refine
        result = refine(a, run, independent_static=static)
        print(result["status"], flush=True)
        return
    run(a)


def run(a):
    if not math.isfinite(a.min_step) or a.min_step <= 0 or a.max_strength_trials < 1:
        raise ValueError('Positive finite minimum step and positive trial budget required')
    if a.spatial_limit is not None and (not math.isfinite(a.spatial_limit) or a.spatial_limit < 0):
        raise ValueError('Nonnegative finite spatial tolerance required')
    if not math.isfinite(a.step) or a.step<=0 or not math.isfinite(a.tolerance) or a.tolerance<=0:raise ValueError('Positive finite search step and tolerance required')
    if not math.isfinite(a.start_fs) or a.start_fs<=0:raise ValueError('Positive finite initial strength factor required')
    a.out.mkdir(parents=True,exist_ok=False);ground=read_ground(a.workbook);start=time.perf_counter()
    key='davis_zero_psi_fs_upper_limit' if a.flow=='davis' else 'static_fs_upper_limit'
    upper=min((b[key] for b in free_face_bounds(ground)),default=None)
    if a.stop_fs is not None:
        if (not math.isfinite(a.stop_fs) or a.stop_fs < a.start_fs
                or (upper is not None and a.stop_fs > upper+SURFACE_BOUND_ROUNDOFF)):
            raise ValueError('Check diagnostic endpoint against start and any surface upper limit')
    elif upper is None or a.start_fs>upper+SURFACE_BOUND_ROUNDOFF:
        raise ValueError('No eligible analytical upper. Use --stop-fs for a diagnostic path only.')
    options=dict(young=a.young,poisson=a.poisson,spacing=a.spacing,cell_area=a.cell_area,cohesionless_area=a.cohesionless_cell_area,
                 surface_band=dict(layers=a.surface_layer,depth=a.surface_depth,area=a.surface_area) if a.surface_layer else None,max_unknowns=a.max_unknowns,memory_mb=a.memory_mb,flow=a.flow,surface_spacing=a.surface_spacing)
    layer_data = layer_settings(a)
    if layer_data: options["layer_materials"] = layer_data
    if getattr(a, "cell_splits", None):
        options["cell_splits"] = a.cell_splits
    model=continuum_model(ground,factor=a.start_fs,**options);save_owned_model(a.out,model)
    report=dict(status='ASSEMBLY_IN_PROGRESS',global_safety_factor=None,safety_factor_estimate=None,strength_factor=a.start_fs,
                run_settings=options, strength_controls=dict(step=a.step, min_step=a.min_step,
                    max_trials=a.max_strength_trials, spatial_limit=a.spatial_limit),
                flow_model=a.flow,source_sha256=ground['source']['sha256'],steps=[],strength_path=[],numerical_rejections=[],
                initial_strength_factor=a.start_fs,requested_interval_tolerance=a.tolerance,
                strength_protocol=f'Complete gravity/water and surcharge at Fs={a.start_fs:g}; then weaken at fixed full load with retained plastic history. An initial Fs below one is a strengthened preload, not an original-strength static solve.',
                elastic_assumptions=dict(default_E_kPa=a.young,default_nu=a.poisson,default_psi_deg=0,overrides=layer_data or {}))
    def save():
        report['seconds']=time.perf_counter()-start
        temporary = a.out/'result.json.tmp'
        temporary.write_text(json.dumps(json_safe(report),indent=2,allow_nan=False),encoding='utf8')
        temporary.replace(a.out/'result.json')
    def progress(fs):
        return lambda values:(a.out/'progress.json').write_text(json.dumps(dict(strength_factor=fs,**values),indent=2),encoding='utf8')
    try:
        previous=None
        if a.baseline:
            model,previous=baseline_inputs(a.baseline,model,ground['source']['sha256'],a.start_fs)
            save_owned_model(a.out,model)
            evidence=a.out/'baseline_input';evidence.mkdir()
            for name in ['model.json','result.json']:shutil.copy2(a.baseline/name,evidence/name)
            report['baseline_evidence']=dict(result_sha256=hashlib.sha256((evidence/'result.json').read_bytes()).hexdigest(),
                initial_strength_factor=previous.get('initial_strength_factor',previous['strength_factor']),
                strength_protocol=previous.get('strength_protocol','Independent fixed-strength staged loading'),
                inherited_strength_path=previous.get('strength_path',[]))
        problem=PrescribedPlasticProblem(model);problem.progress_callback=progress(a.start_fs)
        print('Assembled initial Fs',a.start_fs,'in',problem.assembly_seconds,'seconds',flush=True)
        if previous is not None:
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
        passing=a.start_fs;report.update(status='BASELINE_COMPLETE',last_accepted_factor=2.,accepted_state=state.to_dict());save()
        def attempt(target):
            nonlocal problem, state, model
            target_model = continuum_model(ground, factor=target, **options)
            candidate, parent, transition = prepare(problem, state, target_model)
            candidate.progress_callback = progress(target)
            trial = candidate.trial(2., parent)
            accepted = candidate.commit(parent, trial)
            problem, state, model = candidate, accepted, target_model
            report['strength_path'].append(dict(fs=target, transition=transition, trial=trial.report))
            report.update(status='STRENGTH_PATH_IN_PROGRESS', strength_factor=target,
                          accepted_state=state.to_dict())
            save_owned_model(a.out, model)
            save()
            print('Accepted strength Fs', target, flush=True)

        def reject_strength(parent_fs, target, error):
            report['numerical_rejections'].append(dict(stage='strength', from_fs=parent_fs,
                to_fs=target, error_code=error.code, detail=getattr(error, 'report', {})))
            save()

        passing = advance_strength(passing, upper if a.stop_fs is None else a.stop_fs, a.tolerance, a.step, attempt,
                                   on_reject=reject_strength, min_step=a.min_step,
                                   max_trials=a.max_strength_trials, checkpoint=a.stop_fs is not None)
        from spatial_study import write_state
        report['measurements'] = write_state(problem, state, a.out, a.strain_threshold)
        report["branch_review_required"] = needs_branch_review(report)
        if a.spatial_limit is not None:
            report['spatial_audit'] = assess_spatial(problem, state, a.spatial_limit,
                                                     retained_points=getattr(a, "retained_points", ()))
            if not report['spatial_audit']['passed']:
                report.update(status='UNRESOLVED_SPATIAL_VALIDATION', safety_factor_estimate=None)
                save()
                print(report['status'], flush=True)
                return
        if report["branch_review_required"]:
            report.update(status='UNRESOLVED_BRANCH_SELECTION', safety_factor_estimate=None)
        elif a.stop_fs is not None:
            report.update(status='DIAGNOSTIC_PATH_COMPLETE', safety_factor_estimate=None,
                          diagnostic_endpoint=a.stop_fs)
        else:
            estimate = interval_estimate(ground, passing, a.tolerance, a.flow)
            report.update(status='CONVERGED_SRM_ESTIMATE',safety_factor_interval=estimate,safety_factor_estimate=estimate['estimate'])
    except Exception as error:
        report.update(status='UNRESOLVED_STRENGTH_PATH',error_code=getattr(error,'code',type(error).__name__),error=str(error),detail=getattr(error,'report',{}),global_safety_factor=None,safety_factor_estimate=None)
    save();print(report['status'],flush=True)


if __name__=='__main__':main()
