"""Policy-v2 boundary and false-admission regressions plus historical assessment."""
import copy
import hashlib
import json
from decimal import Decimal
from run_v1 import ROOT, HERE
from elasticbem.srm_acceptance import assess_srm,reference_comparison

# Test assertions copied from PR #16 at 9507f075; only the I/O paths
# and helpers are local to this validation folder.
OUT=HERE/'srm_acceptance_v2'


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def valid(fs):
    frame=dict(converged=True,parent_preserved=True,boundary_residual=1e-10,constitutive_stress_residual=1e-10,
               local_state_residual=1e-10,relative_force_imbalance=1e-9)
    return dict(Fs=fs,classification='confirmed_limit',limit_method='manufactured confirmed limit for evaluator tests',
        model_contract=dict(material_model='mohr_coulomb',state='plane_strain',psi_deg=0.,hardening_modulus=0.,cohesion_rule='c/F',friction_rule='atan(tan(phi)/F)'),
        initial_strength_factor=.4,
        model_verified=True,history_connected=True,limit_confirmed=True,independent_limit_diagnostic=True,
        tolerance_profile='strict',physical_history=[frame],search_resolution=.005,Fs_uncertainty=.0025,
        discretizations=[dict(id=f'L{i}',Fs=fs*(1-.005*(2-i)),limit_confirmed=True,physical_history=[frame]) for i in range(3)],
        increment_study=dict(assessed_converged=True,relative_difference=.001),
        independent_diagnostics=dict(evaluated=True,maximum=.6,rms=.02,weighted_rms=.01,p95=.04,yield_area_fraction=.002,
             area_weighting='fixed stratified support areas',design_holdout_separated=True,unresolved_mechanism_controlling_violation=False),
        overestimate_review=dict(independent_confirmation=True,conclusion='manufactured independent confirmation'))


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    path=ROOT/'docs/elastoplastic_bem/p8_srm_acceptance_v2.json';policy=read(path);tests=[]
    for case in policy['cases']:
        for distance,tier in [('0.01','excellent'),('0.03','high_accuracy'),('0.05','practical_candidate'),('0.1','additional_validation')]:
            for direction in ('low','high'):
                reference=min(case['espfem'],case['fem']) if direction=='low' else max(case['espfem'],case['fem'])
                factor=Decimal(1)-Decimal(distance) if direction=='low' else Decimal(1)+Decimal(distance)
                fs=float(Decimal(str(reference))*factor)
                got=reference_comparison(fs,case,policy);assert got['tier']==tier,(case,distance,fs,got)
                result=assess_srm(case['id'],valid(fs),policy)
                assert result['status']==('ADDITIONAL_VALIDATION' if distance=='0.1' else 'PASS_BENCHMARK'),result
                tests.append(dict(test='reference boundary',case=case['id'],distance=distance,direction=direction,status='PASS'))
    good=valid(.69)
    mutations=[('unconfirmed Fs',lambda d:d.update(Fs=None)),('solver failure',lambda d:d.update(classification='solver_failure')),
        ('equilibrium root',lambda d:d.update(classification='accepted_equilibrium')),('different model',lambda d:d.update(model_verified=False)),
        ('missing limit',lambda d:d.update(limit_confirmed=False)),('disconnected history',lambda d:d.update(history_connected=False)),
        ('relaxed tolerance',lambda d:d.update(tolerance_profile='A')),('force error',lambda d:d['physical_history'][0].update(relative_force_imbalance=1.1e-7)),
        ('missing diagnostics',lambda d:d.pop('independent_diagnostics')),('controlling violation',lambda d:d['independent_diagnostics'].update(unresolved_mechanism_controlling_violation=True)),
        ('coarse search',lambda d:d.update(search_resolution=.006)),('insufficient levels',lambda d:d.update(discretizations=d['discretizations'][:2])),
        ('nonmonotonic levels',lambda d:d['discretizations'][1].update(Fs=.70)),('unconverged levels',lambda d:d['discretizations'][1].update(Fs=.65)),
        ('missing increment study',lambda d:d.pop('increment_study')),('missing uncertainty',lambda d:d.pop('Fs_uncertainty')),
        ('related flow',lambda d:d['model_contract'].update(psi_deg=5.)),('hardening model',lambda d:d['model_contract'].update(hardening_modulus=1.)),
        ('incorrect strength rule',lambda d:d['model_contract'].update(cohesion_rule='constant')),
        ('Case1 unstrengthened start',lambda d:d.update(initial_strength_factor=1.))]
    for name,mutate in mutations:
        data=copy.deepcopy(good);mutate(data);result=assess_srm('Case1',data,policy)
        assert result['status']=='UNDETERMINED' and result['Fs'] is None,(name,result)
        tests.append(dict(test=name,status='PASS',reasons=result['reasons']))
    data=valid(.72);data.pop('overestimate_review')
    assert assess_srm('Case1',data,policy)['status']=='UNDETERMINED'
    data=valid(.69);data['independent_diagnostics']['maximum']=.9
    assert assess_srm('Case1',data,policy)['status']=='PASS_BENCHMARK'
    assert assess_srm('Case1',valid(.8),policy)['status']=='UNMET_REFERENCE'
    for value in (float('nan'),float('inf'),-1.,True,10**1000):
        data=valid(.69);data['Fs']=value
        assert assess_srm('Case1',data,policy)['status']=='UNDETERMINED'
    write(OUT/'regression.json',dict(status='PASS',tests=tests,large_maximum_is_diagnostic=True,overestimate_review_required=True))
    historical=[]
    for case in policy['cases']:
        evidence=dict(Fs=None,classification='accepted_equilibrium',historical_equilibrium_F=case['historical_equilibrium_F'])
        write(OUT/f"{case['id']}_historical_evidence.json",evidence)
        result=assess_srm(case['id'],evidence,policy)
        result['historical_equilibrium_F']=case['historical_equilibrium_F']
        result['equilibrium_reference_diagnostic']=reference_comparison(case['historical_equilibrium_F'],case,policy)
        assert result['Fs'] is None and result['status']=='UNDETERMINED'
        historical.append(result)
    print(f'{len(tests)} recorded PR16 checks passed; additional guard and historical assertions completed.')
    write(OUT/'historical_assessment.json',dict(schema_version=2,policy_hash=digest(path),cases=historical,
          cylinder_criteria_unchanged=True,P8='UNMET',scope='Recorded equilibrium roots remain unconfirmed safety factors.'))


if __name__=='__main__':main()
