"""Regression for the approved SRM-only tolerance profile srm_v3 (policy v3 addendum A1)."""
import copy
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.acceptance_v3 import assess_cylinder,assess_feature
from elasticbem.srm_acceptance import assess_srm

PROFILE='srm_v3'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def digest(p):return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def frame(boundary=1e-6,constitutive=1e-10,local=1e-10,force=5e-5):
    return dict(converged=True,parent_preserved=True,boundary_residual=boundary,constitutive_stress_residual=constitutive,
                local_state_residual=local,relative_force_imbalance=force)


def valid(fs=.69,profile=PROFILE):
    f=frame() if profile==PROFILE else frame(1e-10,1e-10,1e-10,1e-9)
    data=dict(Fs=fs,run_id='profile-run',classification='confirmed_limit',limit_method='manufactured confirmed limit for evaluator tests',
        model_contract=dict(material_model='mohr_coulomb',state='plane_strain',psi_deg=0.,hardening_modulus=0.,cohesion_rule='c/F',friction_rule='atan(tan(phi)/F)'),
        initial_strength_factor=.4,model_verified=True,history_connected=True,limit_confirmed=True,independent_limit_diagnostic=True,
        tolerance_profile=profile,physical_history=[f],search_resolution=.005,Fs_uncertainty=.0025,
        discretizations=[dict(id=f'L{i}',Fs=fs*(1-.005*(2-i)),limit_confirmed=True,physical_history=[f]) for i in range(3)],
        increment_study=dict(assessed_converged=True,relative_difference=.001),
        independent_diagnostics=dict(evaluated=True,maximum=.6,rms=.02,weighted_rms=.01,p95=.04,yield_area_fraction=.002,
             area_weighting='fixed stratified support areas',design_holdout_separated=True,unresolved_mechanism_controlling_violation=False),
        overestimate_review=dict(independent_confirmation=True,conclusion='manufactured independent confirmation'))
    if profile==PROFILE:
        data['tolerance_sensitivity']=dict(run_id='tight-run',Fs_tight=fs*1.002,tight_tolerances=dict(boundary=1e-6,force=1e-5),
            classification='confirmed_limit',limit_method=data['limit_method'],same_mechanism_verified=True,limit_confirmed=True,
            search_resolution=.005,physical_history=[frame(5e-7,1e-10,1e-10,5e-6)])
    return data


def cylinder_valid():
    f=frame(1e-10,1e-10,1e-10,1e-9)
    return dict(reference_conditions_verified=True,history_verified=True,geometry_coverage_verified=True,
        normal_pressure_verified=True,residual_normalization_verified=True,tolerance_profile='strict',physical_history=[f],
        samples=dict(metric='area_weighted_discrete_L2',frozen=True,positive_weights_verified=True,area=2.356194490192345,
             stress_floor=1.,displacement_floor=1e-12,quadrature_convergence_verified=True),
        independent_point_audit=dict(completed=True,unresolved_controlling_violation=False),
        refinement_studies=[dict(factor=k,levels=['coarse','medium','fine'],factor_separation_verified=True,nonmonotonic=False) for k in ('radial','angular','geometry')],
        relative_errors=dict(stress_L2=.02,displacement_L2=.01,plastic_radius=.02,dissipation=.02,refinement_response=.02))


def main():
    policy_path=ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json';policy=read(policy_path)
    srm_path=ROOT/'docs/elastoplastic_bem/p8_srm_acceptance_v2.json';srm=read(srm_path)
    profile=policy['adopted_profiles'][PROFILE]
    assert profile['sensitivity_gate']['Fs_relative_max']==.005 and profile['tolerances']['local']==1e-8
    assert policy['strict']['force']==1e-7 and policy['sensitivity_only']['srm']['force']==1e-4  # old values preserved
    results=[]

    def run(case,data):return assess_feature('P8','srm',dict(data,case=case),policy,srm)

    def expect(name,data,status,reason=None,case='Case1'):
        result=run(case,data)
        assert result['status']==status and result['release_authorized'] is False,(name,result)
        if status!='PASS_BENCHMARK':assert result['Fs'] is None,(name,result)
        if reason:assert reason in result['reasons'],(name,result)
        results.append(dict(test=name,status='PASS',result=result['status'],reasons=result['reasons']))
        return result

    # accepted with good evidence, for every case and strict unchanged
    for case in srm['cases']:
        mid=(case['espfem']+case['fem'])/2
        r=expect('profile accepted with sensitivity evidence '+case['id'],valid(mid),'PASS_BENCHMARK',case=case['id'])
        assert r['tolerance_profile']==PROFILE and r['profile_sensitivity']['Fs_relative_difference']<=.005
    expect('strict unchanged (accepted)',valid(.69,'strict'),'PASS_BENCHMARK')
    strict_force=valid(.69,'strict');strict_force['physical_history'][0]['relative_force_imbalance']=1.1e-7
    expect('strict force 1.1e-7 still rejected',strict_force,'UNDETERMINED','STRICT_PHYSICAL_GATE_UNMET')
    strict_no_sens=valid(.69,'strict')
    assert 'tolerance_sensitivity' not in strict_no_sens
    for name in ('A','srm_candidate','tight','srm_v4'):
        expect('unknown profile name '+name,valid(.69,name),'UNDETERMINED','SENSITIVITY_PROFILE_REQUIRES_STRICT_RECERTIFICATION')
    # v2 judge called directly (no profile policy) stays strict
    direct=assess_srm('Case1',valid(),srm)
    assert direct['status']=='UNDETERMINED' and 'SENSITIVITY_PROFILE_REQUIRES_STRICT_RECERTIFICATION' in direct['reasons']
    results.append(dict(test='v2 judge without profile policy stays strict',status='PASS'))
    # an unapproved profile definition is not accepted
    off=copy.deepcopy(policy);off['adopted_profiles'][PROFILE]['approved']=False
    r=assess_feature('P8','srm',dict(valid(),case='Case1'),off,srm)
    assert r['status']=='UNDETERMINED' and 'SENSITIVITY_PROFILE_REQUIRES_STRICT_RECERTIFICATION' in r['reasons']
    results.append(dict(test='unapproved profile ignored',status='PASS'))

    mutations=[
     ('missing sensitivity evidence',lambda d:d.pop('tolerance_sensitivity'),'SRM_PROFILE_SENSITIVITY_EVIDENCE_REQUIRED'),
     ('empty sensitivity evidence',lambda d:d.update(tolerance_sensitivity={}),'SRM_PROFILE_SENSITIVITY_EVIDENCE_REQUIRED'),
     ('non-dict sensitivity evidence',lambda d:d.update(tolerance_sensitivity=[1]),'SRM_PROFILE_SENSITIVITY_EVIDENCE_REQUIRED'),
     ('Fs diff 0.6% (above 0.5%)',lambda d:d['tolerance_sensitivity'].update(Fs_tight=d['Fs']/1.006),'SRM_PROFILE_FS_SENSITIVITY_EXCEEDED'),
     ('Fs diff below tight (-0.6%)',lambda d:d['tolerance_sensitivity'].update(Fs_tight=d['Fs']/.994),'SRM_PROFILE_FS_SENSITIVITY_EXCEEDED'),
     ('tight boundary only 5x',lambda d:d['tolerance_sensitivity']['tight_tolerances'].update(boundary=2e-6),'SRM_PROFILE_TIGHT_TOLERANCE_INSUFFICIENT'),
     ('tight force only 5x',lambda d:d['tolerance_sensitivity']['tight_tolerances'].update(force=2e-5),'SRM_PROFILE_TIGHT_TOLERANCE_INSUFFICIENT'),
     ('tight tolerance missing',lambda d:d['tolerance_sensitivity'].pop('tight_tolerances'),'SRM_PROFILE_TIGHT_TOLERANCE_INSUFFICIENT'),
     ('tight run residual above its tolerance',lambda d:d['tolerance_sensitivity']['physical_history'][0].update(relative_force_imbalance=2e-5),'SRM_PROFILE_TIGHT_RUN_PHYSICAL_GATE_UNMET'),
     ('tight run local MC above 1e-8',lambda d:d['tolerance_sensitivity']['physical_history'][0].update(constitutive_stress_residual=2e-8),'SRM_PROFILE_TIGHT_RUN_PHYSICAL_GATE_UNMET'),
     ('tight run not converged',lambda d:d['tolerance_sensitivity']['physical_history'][0].update(converged=False),'SRM_PROFILE_TIGHT_RUN_PHYSICAL_GATE_UNMET'),
     ('tight run limit unconfirmed',lambda d:d['tolerance_sensitivity'].update(limit_confirmed=False),'SRM_PROFILE_TIGHT_RUN_UNCONFIRMED'),
     ('tight run coarse search',lambda d:d['tolerance_sensitivity'].update(search_resolution=.01),'SRM_PROFILE_TIGHT_RUN_UNCONFIRMED'),
     ('tight classification differs',lambda d:d['tolerance_sensitivity'].update(classification='accepted_equilibrium'),'SRM_PROFILE_ROOT_CLASSIFICATION_MISMATCH'),
     ('tight limit method differs',lambda d:d['tolerance_sensitivity'].update(limit_method='other'),'SRM_PROFILE_ROOT_CLASSIFICATION_MISMATCH'),
     ('mechanism not verified',lambda d:d['tolerance_sensitivity'].update(same_mechanism_verified=False),'SRM_PROFILE_ROOT_CLASSIFICATION_MISMATCH'),
     ('same run reused as tight run',lambda d:d['tolerance_sensitivity'].update(run_id='profile-run'),'SRM_PROFILE_DISTINCT_TIGHT_RUN_REQUIRED'),
     ('missing run ids',lambda d:d.pop('run_id'),'SRM_PROFILE_DISTINCT_TIGHT_RUN_REQUIRED'),
     ('tight Fs missing',lambda d:d['tolerance_sensitivity'].pop('Fs_tight'),'SRM_PROFILE_TIGHT_FS_REQUIRED'),
     ('tight Fs NaN',lambda d:d['tolerance_sensitivity'].update(Fs_tight=float('nan')),'SRM_PROFILE_TIGHT_FS_REQUIRED'),
     ('tight Fs bool',lambda d:d['tolerance_sensitivity'].update(Fs_tight=True),'SRM_PROFILE_TIGHT_FS_REQUIRED'),
     ('local MC 1.1e-8',lambda d:d['physical_history'][0].update(constitutive_stress_residual=1.1e-8),'SRM_PROFILE_LOCAL_MC_GATE_UNMET'),
     ('local state 1.1e-8',lambda d:d['physical_history'][0].update(local_state_residual=1.1e-8),'SRM_PROFILE_LOCAL_MC_GATE_UNMET'),
     ('resultant 1.1e-4',lambda d:d['physical_history'][0].update(relative_force_imbalance=1.1e-4),'SRM_PROFILE_GLOBAL_GATE_UNMET'),
     ('global residual 1.1e-5',lambda d:d['physical_history'][0].update(boundary_residual=1.1e-5),'SRM_PROFILE_GLOBAL_GATE_UNMET'),
     ('NaN residual',lambda d:d['physical_history'][0].update(relative_force_imbalance=float('nan')),'SRM_PROFILE_GLOBAL_GATE_UNMET'),
     ('level residual above profile',lambda d:d['discretizations'][0]['physical_history'][0].update(relative_force_imbalance=1.1e-4),'DISCRETIZATION_EVIDENCE_REQUIRED'),
     ('not converged history',lambda d:d['physical_history'][0].update(converged=False),'UNVERIFIED_PHYSICAL_HISTORY'),
     ('missing history',lambda d:d.pop('physical_history'),'MISSING_PHYSICAL_HISTORY'),
     ('solver failure never Fs',lambda d:d.update(classification='solver_failure'),'LIMIT_CLASSIFICATION_REQUIRED'),
     ('coarse search',lambda d:d.update(search_resolution=.006),'SEARCH_RESOLUTION_UNMET'),
     ('unconverged levels',lambda d:d['discretizations'][1].update(Fs=.65),'FS_DISCRETIZATION_UNCONVERGED'),
     ('reference distance >10%',lambda d:d.update(Fs=.9),None)]
    for name,mutate,reason in mutations:
        data=valid();mutate(data)
        if name=='reference distance >10%':
            data=valid(.9);r=run('Case1',data);assert r['status']=='UNMET_REFERENCE' and r['Fs']==.9
            results.append(dict(test=name,status='PASS',result=r['status']));continue
        expect(name,data,'UNDETERMINED',reason)
    # exact 0.5% boundary accepted (Decimal), just above rejected
    data=valid(.69);data['Fs']=1.005;data['tolerance_sensitivity']['Fs_tight']=1.0
    r=run('Case1',data);assert r['profile_sensitivity']['Fs_relative_difference']==.005
    assert 'SRM_PROFILE_FS_SENSITIVITY_EXCEEDED' not in r['reasons'],r
    data['tolerance_sensitivity']['Fs_tight']=.9999
    assert 'SRM_PROFILE_FS_SENSITIVITY_EXCEEDED' in run('Case1',data)['reasons']
    # exactly 10x tighter is allowed (Decimal comparison); strict-level comparison also allowed
    data=valid();data['tolerance_sensitivity']['tight_tolerances']=dict(boundary=1e-6,force=1e-5)
    assert run('Case1',data)['status']=='PASS_BENCHMARK'
    data=valid();data['tolerance_sensitivity'].update(tight_tolerances=dict(boundary=1e-8,force=1e-7),physical_history=[frame(1e-10,1e-10,1e-10,1e-9)])
    assert run('Case1',data)['status']=='PASS_BENCHMARK'
    results.append(dict(test='boundary thresholds (10x, strict comparison, 0.5%)',status='PASS'))

    # not applicable to non-SRM assessments
    cyl=cylinder_valid();assert assess_cylinder(cyl,policy)['status']=='PASS'
    cyl['tolerance_profile']=PROFILE
    cyl['physical_history']=[frame()]
    r=assess_cylinder(cyl,policy)
    assert r['status']=='UNDETERMINED' and 'SENSITIVITY_PROFILE_IS_NOT_ADOPTED' in r['reasons'] and 'SRM_PROFILE_NOT_APPLICABLE_TO_THIS_FEATURE' in r['reasons'],r
    results.append(dict(test='cylinder rejects srm_v3',status='PASS',reasons=r['reasons']))
    cyl=cylinder_valid();cyl['physical_history'][0]['relative_force_imbalance']=1.1e-7
    assert assess_cylinder(cyl,policy)['status']=='UNDETERMINED'
    for phase,feature in (('P8','footing'),('P8','benchmark'),('P9','release'),('P0','regression'),('P7','fmm')):
        r=assess_feature(phase,feature,valid(),policy,srm)
        assert r['status']=='NOT_RUN' and 'SRM_PROFILE_NOT_APPLICABLE_TO_THIS_FEATURE' in r['reasons'] and r['release_authorized'] is False
        results.append(dict(test=f'{phase}/{feature} rejects srm_v3',status='PASS'))
    # SRM cases with wrong case id / missing policy
    assert assess_feature('P8','srm',dict(valid(),case='Case9'),policy,srm)['status']=='UNDETERMINED'
    assert assess_feature('P8','srm',dict(valid(),case='Case1'),policy)['status']=='UNDETERMINED'
    # profile policy in v3 json must not alter strict/sensitivity values
    protected=[ROOT/'docs/elastoplastic_bem/specification.yaml',ROOT/'validation/elastoplastic/P8/gate_status.json']
    out=Path(__file__).parent/'srm_profile_regression.json'
    record=dict(status='PASS',tests=results,policy_hash=digest(policy_path),srm_policy_hash=digest(srm_path),
        protected_hashes={str(p.relative_to(ROOT)):digest(p) for p in protected if p.exists()},
        scope='P8/srm only; strict default elsewhere',release_authorized=False)
    if out.exists():
        raise SystemExit('Refusing to overwrite '+str(out))
    out.write_text(json.dumps(record,indent=2,ensure_ascii=False)+'\n',encoding='utf-8',newline='\n')
    print('PASS',len(results),'checks')


if __name__=='__main__':main()
