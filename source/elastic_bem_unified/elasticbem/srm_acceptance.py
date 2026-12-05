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


def physical_reasons(frames, policy, profile=False):
    """Strict residual gate; with profile=True the reasons name the failed group.

    The limits always come from policy['physical_default']; this function never
    relaxes them by itself. A relaxed set is only passed in by assess_srm for an
    adopted, approved, SRM-scoped profile.
    """
    if not isinstance(frames, list) or not frames:
        return ['MISSING_PHYSICAL_HISTORY']
    names = {'boundary': 'boundary_residual', 'constitutive': 'constitutive_stress_residual',
             'local': 'local_state_residual', 'force': 'relative_force_imbalance'}
    found = []
    for frame in frames:
        if not isinstance(frame, dict) or frame.get('converged') is not True or frame.get('parent_preserved') is not True:
            return ['UNVERIFIED_PHYSICAL_HISTORY']
        for key, name in names.items():
            value = frame.get(name)
            if not finite(value) or value > policy['physical_default'][key]:
                if not profile:
                    return ['STRICT_PHYSICAL_GATE_UNMET']
                reason = ('SRM_PROFILE_LOCAL_MC_GATE_UNMET' if key in ('constitutive', 'local')
                          else 'SRM_PROFILE_GLOBAL_GATE_UNMET')
                if reason not in found:
                    found.append(reason)
    return found


def _profile_for(name, profiles):
    """Return the approved SRM-scoped profile definition, else None."""
    if not isinstance(name, str) or not isinstance(profiles, dict):
        return None
    profile = profiles.get(name)
    if not isinstance(profile, dict) or profile.get('approved') is not True:
        return None
    if 'P8/srm' not in profile.get('scope', []):
        return None
    return profile


def _profile_policy(profile):
    return dict(physical_default={k: profile['tolerances'][k]
                                  for k in ('boundary', 'constitutive', 'local', 'force')})


def profile_sensitivity(evidence, fs, profile, srm_policy):
    """Tolerance-sensitivity gate for an adopted SRM profile.

    Returns (reasons, summary). Missing or inconsistent evidence never passes.
    """
    gate = profile['sensitivity_gate']
    sens = evidence.get('tolerance_sensitivity')
    summary = dict(required_Fs_relative_max=gate['Fs_relative_max'],
                   required_tight_factor_min=gate['tight_factor_min'])
    if not isinstance(sens, dict) or not sens:
        return ['SRM_PROFILE_SENSITIVITY_EVIDENCE_REQUIRED'], summary
    reasons = []
    run, tight_run = evidence.get('run_id'), sens.get('run_id')
    if (not isinstance(run, str) or not run or not isinstance(tight_run, str) or not tight_run
            or run == tight_run):
        reasons.append('SRM_PROFILE_DISTINCT_TIGHT_RUN_REQUIRED')
    tolerances = sens.get('tight_tolerances')
    tolerances = tolerances if isinstance(tolerances, dict) else {}
    factor = gate['tight_factor_min']
    tight_ok = True
    for key in ('boundary', 'force'):
        limit = profile['tolerances'][key]
        value = tolerances.get(key)
        # Decimal avoids float round-off at the exact 10x boundary (1e-5/10).
        if not finite(value, positive=True) or Decimal(str(value)) * Decimal(str(factor)) > Decimal(str(limit)):
            tight_ok = False
    if not tight_ok:
        reasons.append('SRM_PROFILE_TIGHT_TOLERANCE_INSUFFICIENT')
    else:
        local = profile['tolerances']['local']
        tight_policy = dict(physical_default=dict(boundary=tolerances['boundary'], constitutive=local,
                                                  local=local, force=tolerances['force']))
        if physical_reasons(sens.get('physical_history'), tight_policy):
            reasons.append('SRM_PROFILE_TIGHT_RUN_PHYSICAL_GATE_UNMET')
    if (sens.get('limit_confirmed') is not True or not finite(sens.get('search_resolution'), positive=True)
            or sens['search_resolution'] > srm_policy['Fs_search_resolution']):
        reasons.append('SRM_PROFILE_TIGHT_RUN_UNCONFIRMED')
    if (sens.get('classification') != evidence.get('classification')
            or sens.get('classification') != 'confirmed_limit'
            or sens.get('limit_method') != evidence.get('limit_method')
            or sens.get('same_mechanism_verified') is not True):
        reasons.append('SRM_PROFILE_ROOT_CLASSIFICATION_MISMATCH')
    tight_fs = sens.get('Fs_tight')
    if not finite(tight_fs, positive=True) or not finite(fs, positive=True):
        reasons.append('SRM_PROFILE_TIGHT_FS_REQUIRED')
    else:
        difference = abs(Decimal(str(fs)) - Decimal(str(tight_fs))) / Decimal(str(tight_fs))
        summary['Fs_relative_difference'] = float(difference)
        if difference > Decimal(str(gate['Fs_relative_max'])):
            reasons.append('SRM_PROFILE_FS_SENSITIVITY_EXCEEDED')
    return reasons, summary


def assess_srm(case_id, evidence, policy, profile_policy=None):
    """Missing or unresolved evidence yields UNDETERMINED, never a safety bound.

    Qualitative confirmations are explicit reviewer inputs. Their supporting
    analyses remain necessary, and local acoustic data cannot confirm a limit.

    profile_policy (optional) maps adopted SRM-only profile names to their
    definitions (policy v3 'adopted_profiles'). Without it, or for any name that
    is not an approved P8/srm profile, only the strict gate applies, exactly as
    in schema 2.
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
    profile = _profile_for(evidence.get('tolerance_profile'), profile_policy)
    physical_policy = policy
    if profile is not None:
        physical_policy = _profile_policy(profile)
        sensitivity_reasons, summary = profile_sensitivity(evidence, fs, profile, policy)
        reasons.extend(sensitivity_reasons)
        result['tolerance_profile'] = evidence['tolerance_profile']
        result['profile_sensitivity'] = summary
    elif evidence.get('tolerance_profile') not in ('strict', 'strict_recertified'):
        reasons.append('SENSITIVITY_PROFILE_REQUIRES_STRICT_RECERTIFICATION')
    reasons.extend(physical_reasons(evidence.get('physical_history'), physical_policy, profile is not None))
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
                           not physical_reasons(row.get('physical_history'), physical_policy, profile is not None) for row in levels)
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
