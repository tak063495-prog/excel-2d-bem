"""Independent off-node constitutive replay for fixed polynomial supports.

Samples belong to physical patches, never to the repeated material locations.
Fields use general P2 source integration; histories start virgin and are
replayed without interpolation or mutation of the accepted nodal history.
"""
from contextlib import nullcontext
import numpy as np
from .adaptive_support import AdaptiveConfig, _sample_cell
from .constitutive_mc import PlasticState, integrate, ConstitutiveError
from .elastoplastic import NonlinearError, _elastic_strain
from .precision import fields, QuadraturePolicy


def audit_polynomial_path(problem, frames, config=None, progress=None,
                          stop_on_violation=False, strength_solver=None):
    """Audit a complete virgin-to-current sequence of CoupledState snapshots.

With strength_solver, frames are SRM frames and the original strength context
is restored even on evaluation failure. Otherwise frames are fixed-material
CoupledState snapshots. This certifies only the specified finite samples.
    """
    if not isinstance(stop_on_violation, bool):
        raise ValueError('stop_on_violation must be boolean.')
    config = AdaptiveConfig() if config is None else config
    if not isinstance(config, AdaptiveConfig):
        raise ValueError('Validated adaptive monitor configuration required.')
    if not hasattr(problem, 'polynomial_groups') or problem.d != 2:
        raise ValueError('Fixed polynomial 2D problem required.')
    if strength_solver is not None and strength_solver.problem is not problem:
        raise ValueError('Strength replay must use the same polynomial problem.')
    frames = tuple(frames)
    if len(frames) < 2:
        raise ValueError('Complete virgin-to-current history required.')
    states = tuple(f.coupled for f in frames) if strength_solver is not None else frames
    for i, state in enumerate(states):
        problem._check_parent(state)
        if len(state.factors) != i or (i and state.factors[:-1] != states[i-1].factors):
            raise ValueError('Complete consecutive load history required.')
        if any(s.step != i for s in state.plastic_states):
            raise ValueError('Material history counters disagree.')
    if states[0].fingerprint() != problem.initial_state().fingerprint():
        raise ValueError('Monitor history must start from the virgin state.')
    before = tuple(s.fingerprint() for s in states)
    points = {}; owners = {}; training = {}; histories = {}
    for k in range(len(problem.regions)):
        query = []; owner = []; train = []
        for group, (region, patch, ids) in enumerate(problem.polynomial_groups):
            if region != k:
                continue
            a = _sample_cell(patch.cell, order=config.monitor_order)
            b = _sample_cell(patch.cell, count=config.audit_samples)
            query.extend(np.vstack([a, b])); owner.extend([group]*(len(a)+len(b)))
            train.extend([True]*len(a)+[False]*len(b))
        if query:
            points[k] = np.array(query); owners[k] = owner; training[k] = train
            histories[k] = [PlasticState() for _ in query]
    policy = QuadraturePolicy(displacement_tol=1e-9, stress_tol=config.stress_tol)
    indicator = np.zeros(len(problem.polynomial_groups)); yield_max = path_max = training_max = audit_max = 0.
    replayed = []; last_fields = {}
    for step, (frame, state) in enumerate(zip(frames[1:], states[1:]), 1):
        F = frame.strength_factor if strength_solver is not None else None
        if progress is not None:
            progress(dict(stage='polynomial_path_monitor', step=step, total=len(states)-1, strength_factor=F))
        context = strength_solver._strength(F) if strength_solver is not None else nullcontext(problem)
        with context as p:
            regions = p.export_regions(state); u, t = p.boundary_fields(state); frame_error = 0.
            for k, query in points.items():
                r = regions[k]
                uv, stress, reports = fields(query, r['mesh'], r['mat'], u[k], t[k], policy)
                if not all(v['converged'] for v in reports):
                    raise NonlinearError('SRM_MONITOR_QUADRATURE_UNMET', 'Independent polynomial field samples were not certified.')
                polynomial = {}
                for group in set(owners[k]):
                    _, patch, ids = p.polynomial_groups[group]
                    polynomial[group] = patch.polynomial(np.array([p.bindings[i][2].elastic.stress(state.plastic_states[i].plastic_strain) for i in ids]))
                errors = []; branches = []
                for number, (s, report, group, is_training) in enumerate(zip(stress, reports, owners[k], training[k])):
                    _, patch, ids = p.polynomial_groups[group]; par = p.bindings[ids[0]][2]
                    principal = np.linalg.eigvalsh(s)[::-1]; scale = max(1., par.c, np.linalg.norm(s))
                    yield_error = max(0., float(max(par.yield_normals@principal-par.intercept)))
                    eigenstress = polynomial[group].evaluate(query[number:number+1])[0]
                    strain = _elastic_strain(s+eigenstress, par.elastic)
                    try:
                        trial = integrate(strain[:2, :2], par, histories[k][number], p.state)
                    except ConstitutiveError as exc:
                        raise NonlinearError('SRM_MONITOR_RETURN_UNMET', 'Independent polynomial monitor return failed.', dict(step=step, patch=group, point=query[number].tolist(), return_code=exc.code)) from exc
                    histories[k][number] = trial.state
                    consistency = float(np.linalg.norm(trial.state.stress-s))
                    uncertainty = max(np.linalg.norm(n) for n in par.yield_normals)*np.linalg.norm(report['error_estimate'][p.d:])
                    error = float((max(yield_error, consistency)+uncertainty)/scale)
                    errors.append(error); branches.append(trial.report['branch'])
                    indicator[group] = max(indicator[group], error); frame_error = max(frame_error, error)
                    yield_max = max(yield_max, (yield_error+uncertainty)/scale)
                    path_max = max(path_max, (consistency+uncertainty)/scale)
                    if is_training: training_max = max(training_max, error)
                    else: audit_max = max(audit_max, error)
                last_fields[str(k)] = dict(points=query.tolist(), owner_patches=owners[k], displacement=uv.tolist(), stress=stress.tolist(),
                    relative_errors=errors, branches=branches, independent_plastic_strain=[s.plastic_strain.tolist() for s in histories[k]],
                    independent_equivalent_plastic_strain=[s.equivalent_plastic_strain for s in histories[k]])
            replayed.append(dict(step=step, strength_factor=F, load_factor=state.factor, maximum_relative_error=frame_error))
        if stop_on_violation and frame_error > config.yield_tolerance:
            break
    if tuple(s.fingerprint() for s in states) != before:
        raise RuntimeError('Polynomial monitor changed accepted history.')
    maximum = float(max(indicator, default=0.)); passed = maximum <= config.yield_tolerance
    return dict(status='PASS_FINITE_SAMPLES' if passed else 'SPATIAL_GATE_UNMET', converged=passed,
        maximum_training_indicator=training_max, maximum_independent_indicator=audit_max, maximum_yield_violation=yield_max,
        maximum_constitutive_path_residual=path_max, cell_indicators=indicator.tolist(), indicator_owner='physical_polynomial_patch',
        tolerance=config.yield_tolerance, sampled_points=sum(len(q) for q in points.values()), replayed_frames=replayed,
        last_fields=last_fields, parent_preserved=True, complete_history_audited=len(replayed)==len(states)-1,
        scope='Independent finite interior samples with general polynomial source quadrature; no continuum bound or Fs conclusion.')
