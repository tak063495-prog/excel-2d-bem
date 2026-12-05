"""Independent finite-point yield and constitutive-path audit for fixed SRM.

Every monitor starts virgin and replays the accepted frames with each frame's
own strength parameters. This is a finite sample audit, not a continuum bound
or a collapse criterion. It never modifies the accepted global history.
"""
import numpy as np
from .adaptive_support import AdaptiveConfig,AdaptiveSolver,_sample_cell
from .constitutive_mc import PlasticState,integrate,ConstitutiveError
from .elastoplastic import NonlinearError,_elastic_strain
from .precision import QuadraturePolicy


def audit_srm_path(solver,accepted,config=None,progress=None,stop_on_violation=False):
    if not isinstance(stop_on_violation,bool):raise ValueError('stop_on_violation must be boolean.')
    solver._check(accepted);problem=solver.problem;config=AdaptiveConfig() if config is None else config
    if not isinstance(config,AdaptiveConfig):raise ValueError('Validated adaptive monitor configuration required.')
    if problem.d!=2:raise ValueError('P8 SRM path audit currently supports 2D only.')
    if hasattr(problem,'polynomial_groups'):
        from .polynomial_monitor import audit_polynomial_path
        return audit_polynomial_path(problem,accepted.frames,config,progress,stop_on_violation,strength_solver=solver)
    before=accepted.fingerprint();points={};owners={};training={};histories={}
    for k,ids in enumerate(problem.region_cells):
        if not ids:continue
        query=[];owner=[];train=[]
        for i in ids:
            a=_sample_cell(problem.bindings[i][1],order=config.monitor_order)
            b=_sample_cell(problem.bindings[i][1],count=config.audit_samples)
            query.extend(np.vstack([a,b]));owner.extend([i]*(len(a)+len(b)));train.extend([True]*len(a)+[False]*len(b))
        points[k]=np.array(query);owners[k]=owner;training[k]=train;histories[k]=[PlasticState() for _ in query]
    evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=config.stress_tol)
    indicator=np.zeros(problem.m);yield_max=0.;path_max=0.;training_max=0.;audit_max=0.;frames=[];last_fields={}
    for step,frame in enumerate(accepted.frames[1:],1):
        if progress is not None:progress(dict(stage='srm_path_monitor',step=step,total=len(accepted.frames)-1,strength_factor=frame.strength_factor))
        with solver._strength(frame.strength_factor) as p:
            regions=p.export_regions(frame.coupled);u,t=p.boundary_fields(frame.coupled);frame_error=0.
            for k,query in points.items():
                if hasattr(p,'monitor_fields'):uv,stress,reports=p.monitor_fields(query,regions[k],u[k],t[k],evaluator.policy)
                else:uv,stress,reports=evaluator._constant_fields2d(query,regions[k],u[k],t[k])
                if not all(r['converged'] for r in reports):raise NonlinearError('SRM_MONITOR_QUADRATURE_UNMET','An independent SRM field sample was not certified.')
                for number,(s,report,i,is_training) in enumerate(zip(stress,reports,owners[k],training[k])):
                    par=p.bindings[i][2];principal=np.linalg.eigvalsh(s)[::-1];scale=max(1.,par.c,np.linalg.norm(s))
                    yield_error=max(0.,float(max(par.yield_normals@principal-par.intercept)))
                    eigenstress=par.elastic.stress(frame.coupled.plastic_states[i].plastic_strain)
                    strain=_elastic_strain(s+eigenstress,par.elastic)
                    try:trial=integrate(strain[:2,:2],par,histories[k][number],p.state)
                    except ConstitutiveError as exc:
                        raise NonlinearError('SRM_MONITOR_RETURN_UNMET','An independent SRM monitor return failed.',dict(step=step,cell=i,point=query[number].tolist(),return_code=exc.code)) from exc
                    histories[k][number]=trial.state;consistency=float(np.linalg.norm(trial.state.stress-s))
                    uncertainty=max(np.linalg.norm(n) for n in par.yield_normals)*np.linalg.norm(report['error_estimate'][p.d:])
                    error=(max(yield_error,consistency)+uncertainty)/scale;indicator[i]=max(indicator[i],error);frame_error=max(frame_error,error)
                    yield_max=max(yield_max,(yield_error+uncertainty)/scale);path_max=max(path_max,(consistency+uncertainty)/scale)
                    if is_training:training_max=max(training_max,error)
                    else:audit_max=max(audit_max,error)
                last_fields[str(k)]=dict(points=query.tolist(),owner_cells=owners[k],displacement=uv.tolist(),stress=stress.tolist(),
                                         independent_plastic_strain=[s.plastic_strain.tolist() for s in histories[k]],
                                         independent_equivalent_plastic_strain=[s.equivalent_plastic_strain for s in histories[k]])
            frames.append(dict(step=step,kind=frame.kind,strength_factor=frame.strength_factor,gravity_load_factor=frame.coupled.factor,maximum_relative_error=frame_error))
        if stop_on_violation and frame_error>config.yield_tolerance:break
    if accepted.fingerprint()!=before:raise RuntimeError('SRM monitor changed accepted global history.')
    maximum=float(max(indicator,default=0.));passed=maximum<=config.yield_tolerance
    return dict(status='PASS_FINITE_SAMPLES' if passed else 'SPATIAL_GATE_UNMET',converged=passed,
                maximum_training_indicator=training_max,maximum_independent_indicator=audit_max,maximum_yield_violation=yield_max,
                maximum_constitutive_path_residual=path_max,cell_indicators=indicator.tolist(),tolerance=config.yield_tolerance,
                sampled_points=sum(len(q) for q in points.values()),replayed_frames=frames,last_fields=last_fields,parent_preserved=True,
                complete_history_audited=len(frames)==len(accepted.frames)-1,
                scope='Finite interior samples plus quadrature uncertainty; no continuum bound, spatial-response convergence or collapse conclusion.')
