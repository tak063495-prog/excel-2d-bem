"""Versioned SRM evidence assessment, separate from deformation diagnostics."""
from decimal import Decimal
import math


def finite(value, positive=False):
    if isinstance(value, bool):
        return False
    try:
        return math.isfinite(value) and (value > 0 if positive else value >= 0)
    except (TypeError, ValueError, OverflowError):
        return False


def reference_comparison(value, case, policy):
    if not finite(value, positive=True):
        return None
    f = Decimal(str(value))
    a = Decimal(str(case['espfem']))
    b = Decimal(str(case['fem']))
    low, high = min(a, b), max(a, b)
    distance = max((low - f) / low, (f - high) / high, Decimal(0))
    tiers = [(Decimal(str(policy[key])), name) for key, name in
             [('excellent', 'excellent'), ('high_accuracy', 'high_accuracy'),
              ('reference_distance_max', 'practical_candidate'), ('conditional_max', 'additional_validation')]]
    tier = next((name for bound, name in tiers if distance <= bound), 'unmet')
    return dict(distance=float(distance), signed_espfem=float((f-a)/a),
                signed_fem=float((f-b)/b), above_reference_upper=f > high, tier=tier)


def physical_reasons(frames, policy):
    if not isinstance(frames, list) or not frames:
        return ['MISSING_PHYSICAL_HISTORY']
    names = {'boundary': 'boundary_residual', 'constitutive': 'constitutive_stress_residual',
             'local': 'local_state_residual', 'force': 'relative_force_imbalance'}
    for frame in frames:
        if not isinstance(frame, dict) or frame.get('converged') is not True or frame.get('parent_preserved') is not True:
            return ['UNVERIFIED_PHYSICAL_HISTORY']
        for key, name in names.items():
            value = frame.get(name)
            if not finite(value) or value > policy['physical_default'][key]:
                return ['STRICT_PHYSICAL_GATE_UNMET']
    return []


def assess_srm(case_id, evidence, policy):
    """Missing or unresolved evidence yields UNDETERMINED, never a safety bound.

    Qualitative confirmations are explicit reviewer inputs. Their supporting
    analyses remain necessary, and local acoustic data cannot confirm a limit.
    """
    if policy.get('schema_version') != 2:
        raise ValueError('SRM acceptance policy schema 2 required.')
    case = next((c for c in policy['cases'] if c['id'] == case_id), None)
    if case is None:
        raise ValueError('Unknown SRM case.')
    if not isinstance(evidence, dict):
        evidence = {}
    fs = evidence.get('Fs')
    result = dict(schema_version=2, case=case_id, status='UNDETERMINED', Fs=None,
                  candidate_Fs=fs if finite(fs, positive=True) else None,
                  reference=reference_comparison(fs, case, policy), reasons=[])
    reasons = result['reasons']
    if not finite(fs, positive=True):
        reasons.append('FS_UNCONFIRMED')
    for key in ('model_verified', 'history_connected', 'limit_confirmed', 'independent_limit_diagnostic'):
        if evidence.get(key) is not True:
            reasons.append(key.upper() + '_REQUIRED')
    contract = evidence.get('model_contract', {})
    expected = dict(material_model='mohr_coulomb', state='plane_strain', psi_deg=0., hardening_modulus=0.,
                    cohesion_rule='c/F', friction_rule='atan(tan(phi)/F)')
    if not isinstance(contract, dict) or any(contract.get(k) != v for k,v in expected.items()):
        reasons.append('ORIGINAL_MATERIAL_AND_REDUCTION_CONTRACT_REQUIRED')
    initial = evidence.get('initial_strength_factor')
    if not finite(initial, positive=True) or (case_id == 'Case1' and initial >= 1):
        reasons.append('INITIAL_STRENGTH_HISTORY_REQUIRED')
    if evidence.get('classification') != 'confirmed_limit' or not isinstance(evidence.get('limit_method'), str) or not evidence['limit_method']:
        reasons.append('LIMIT_CLASSIFICATION_REQUIRED')
    if evidence.get('tolerance_profile') not in ('strict', 'strict_recertified'):
        reasons.append('SENSITIVITY_PROFILE_REQUIRES_STRICT_RECERTIFICATION')
    reasons.extend(physical_reasons(evidence.get('physical_history'), policy))
    width = evidence.get('search_resolution')
    if not finite(width, positive=True) or width > policy['Fs_search_resolution']:
        reasons.append('SEARCH_RESOLUTION_UNMET')
    if not finite(evidence.get('Fs_uncertainty')):
        reasons.append('FS_UNCERTAINTY_REQUIRED')
    levels = evidence.get('discretizations')
    valid_levels = isinstance(levels, list) and len(levels) >= policy['minimum_discretization_levels']
    if valid_levels:
        valid_levels = all(isinstance(row, dict) and isinstance(row.get('id'), str) and row['id'] and
                           finite(row.get('Fs'), positive=True) and row.get('limit_confirmed') is True and
                           not physical_reasons(row.get('physical_history'), policy) for row in levels)
    if valid_levels:
        valid_levels = len({row['id'] for row in levels}) == len(levels)
    if not valid_levels:
        reasons.append('DISCRETIZATION_EVIDENCE_REQUIRED')
    else:
        difference = abs(levels[-1]['Fs'] - levels[-2]['Fs']) / levels[-1]['Fs']
        result['last_discretization_relative_difference'] = difference
        if difference > policy['Fs_refinement_relative_max']:
            reasons.append('FS_DISCRETIZATION_UNCONVERGED')
        changes = [b['Fs']-a['Fs'] for a,b in zip(levels,levels[1:])]
        if any(d > 0 for d in changes) and any(d < 0 for d in changes):
            reasons.append('NONMONOTONIC_DISCRETIZATION_UNRESOLVED')
        if finite(fs, positive=True) and fs != levels[-1]['Fs']:
            reasons.append('FS_DIFFERS_FROM_FINE_DISCRETIZATION')
    increment = evidence.get('increment_study', {})
    if not isinstance(increment, dict) or increment.get('assessed_converged') is not True or not finite(increment.get('relative_difference')):
        reasons.append('INCREMENT_CONVERGENCE_EVIDENCE_REQUIRED')
    diagnostics = evidence.get('independent_diagnostics', {})
    valid_diagnostics = isinstance(diagnostics, dict) and diagnostics.get('evaluated') is True
    if valid_diagnostics:
        valid_diagnostics = all(finite(diagnostics.get(k)) for k in ('maximum', 'rms', 'weighted_rms', 'p95', 'yield_area_fraction'))
        valid_diagnostics = valid_diagnostics and diagnostics['yield_area_fraction'] <= 1 and bool(diagnostics.get('area_weighting'))
        valid_diagnostics = valid_diagnostics and diagnostics.get('design_holdout_separated') is True
    if not valid_diagnostics:
        reasons.append('INDEPENDENT_DIAGNOSTICS_REQUIRED')
    if not isinstance(diagnostics, dict) or diagnostics.get('unresolved_mechanism_controlling_violation') is not False:
        reasons.append('MECHANISM_CONTROLLING_VIOLATION_UNRESOLVED')
    if result['reference'] and result['reference']['above_reference_upper']:
        review = evidence.get('overestimate_review', {})
        if not isinstance(review, dict) or review.get('independent_confirmation') is not True or not review.get('conclusion'):
            reasons.append('OVERESTIMATE_INDEPENDENT_REVIEW_REQUIRED')
    if reasons:
        return result
    result['Fs'] = fs
    tier = result['reference']['tier']
    if tier in ('excellent', 'high_accuracy', 'practical_candidate'):
        result['status'] = 'PASS_BENCHMARK'
    elif tier == 'additional_validation':
        result['status'] = 'ADDITIONAL_VALIDATION'
    else:
        result['status'] = 'UNMET_REFERENCE'
    return result
