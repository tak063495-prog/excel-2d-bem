"""Purpose-specific assessment. Strict certification is the default; the only relaxed
profile is the approved SRM-only profile in policy['adopted_profiles'], routed to
srm_acceptance.assess_srm and gated on tolerance-sensitivity evidence."""
from .srm_acceptance import finite, physical_reasons, assess_srm


def srm_only_profile(evidence, policy):
    """True when the evidence asks for an adopted SRM-only tolerance profile."""
    name = evidence.get('tolerance_profile') if isinstance(evidence, dict) else None
    profiles = policy.get('adopted_profiles')
    return isinstance(name, str) and isinstance(profiles, dict) and name in profiles


def assess_cylinder(evidence, policy):
    if policy.get('schema_version') != 3:
        raise ValueError('Validation policy schema 3 required.')
    if not isinstance(evidence, dict):
        evidence = {}
    result = dict(schema_version=3, benchmark='P8/cylinder', status='UNDETERMINED',
                  reasons=[], release_authorized=False)
    if evidence.get('execution_status') in ('NOT_RUN', 'SKIPPED_BUDGET'):
        result['status'] = evidence['execution_status']
        return result
    reasons = result['reasons']
    for key in ('reference_conditions_verified', 'history_verified', 'geometry_coverage_verified',
                'normal_pressure_verified', 'residual_normalization_verified'):
        if evidence.get(key) is not True:
            reasons.append(key.upper() + '_REQUIRED')
    if evidence.get('tolerance_profile') != 'strict':
        reasons.append('SENSITIVITY_PROFILE_IS_NOT_ADOPTED')
        if srm_only_profile(evidence, policy):
            reasons.append('SRM_PROFILE_NOT_APPLICABLE_TO_THIS_FEATURE')
    reasons.extend(physical_reasons(evidence.get('physical_history'), dict(physical_default=policy['strict'])))
    samples = evidence.get('samples', {})
    if not isinstance(samples, dict):
        samples = {}
    if samples.get('metric') != 'area_weighted_discrete_L2' or samples.get('frozen') is not True:
        reasons.append('FROZEN_AREA_WEIGHTED_L2_REQUIRED')
    if samples.get('positive_weights_verified') is not True or not finite(samples.get('area'), positive=True):
        reasons.append('POSITIVE_AREA_WEIGHTS_REQUIRED')
    if not finite(samples.get('stress_floor'), positive=True) or not finite(samples.get('displacement_floor'), positive=True):
        reasons.append('PHYSICAL_L2_FLOORS_REQUIRED')
    if samples.get('quadrature_convergence_verified') is not True:
        reasons.append('L2_QUADRATURE_CONVERGENCE_REQUIRED')
    audit = evidence.get('independent_point_audit', {})
    if not isinstance(audit, dict) or audit.get('completed') is not True or audit.get('unresolved_controlling_violation') is not False:
        reasons.append('INDEPENDENT_POINT_DIAGNOSIS_UNRESOLVED')
    studies = evidence.get('refinement_studies', [])
    if not isinstance(studies, list):
        studies = []
    for factor in ('radial', 'angular', 'geometry'):
        study = next((s for s in studies if isinstance(s, dict) and s.get('factor') == factor), {})
        levels = study.get('levels', [])
        valid = isinstance(levels, list) and all(isinstance(v, str) and v for v in levels)
        valid = valid and len(set(levels)) >= policy['minimum_refinement_levels']
        if not valid or study.get('factor_separation_verified') is not True:
            reasons.append(factor.upper() + '_REFINEMENT_EVIDENCE_REQUIRED')
        if study.get('nonmonotonic') is not False and study.get('additional_error_assessment') is not True:
            reasons.append(factor.upper() + '_NONMONOTONIC_ASSESSMENT_REQUIRED')
    values = evidence.get('relative_errors', {})
    if not isinstance(values, dict):
        values = {}
    targets = policy['phase_targets']['P8']['cylinder']
    result['targets'] = targets.copy()
    missing = [key for key in targets if not finite(values.get(key))]
    if missing:
        reasons.append('MISSING_OUTPUT_ERRORS')
        result['missing_metrics'] = missing
    failed = [key for key, target in targets.items() if finite(values.get(key)) and values[key] > target]
    result['failed_metrics'] = failed
    if reasons:
        return result
    result['status'] = 'FAIL' if failed else 'PASS'
    return result


def assess_feature(phase, feature, evidence, policy, srm_policy=None):
    if policy.get('schema_version') != 3:
        raise ValueError('Validation policy schema 3 required.')
    if not isinstance(evidence, dict):
        evidence = {}
    if phase == 'P8' and feature == 'cylinder':
        return assess_cylinder(evidence, policy)
    if phase == 'P8' and feature == 'srm':
        if srm_policy is None:
            return dict(status='UNDETERMINED', reasons=['SRM_V2_POLICY_REQUIRED'], release_authorized=False)
        if evidence.get('case') not in [c['id'] for c in srm_policy['cases']]:
            return dict(status='UNDETERMINED', Fs=None, reasons=['SRM_CASE_REQUIRED'], release_authorized=False)
        result = assess_srm(evidence.get('case'), evidence, srm_policy,
                            profile_policy=policy.get('adopted_profiles'))
        result['validation_policy_version'] = 3
        result['release_authorized'] = False
        return result
    reasons = ['FEATURE_ASSESSMENT_NOT_IMPLEMENTED']
    if srm_only_profile(evidence, policy):
        reasons.append('SRM_PROFILE_NOT_APPLICABLE_TO_THIS_FEATURE')
    return dict(schema_version=3, phase=phase, feature=feature, status='NOT_RUN',
                reasons=reasons, release_authorized=False)
