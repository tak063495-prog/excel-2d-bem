"""Schema-v3 output targets and safeguards, preserving existing phase dependencies."""
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.acceptance_v3 import assess_cylinder,assess_feature


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def digest(p):return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def valid():
    frame=dict(converged=True,parent_preserved=True,boundary_residual=1e-10,constitutive_stress_residual=1e-10,local_state_residual=1e-10,relative_force_imbalance=1e-9)
    return dict(reference_conditions_verified=True,history_verified=True,geometry_coverage_verified=True,
        normal_pressure_verified=True,residual_normalization_verified=True,tolerance_profile='strict',physical_history=[frame],
        samples=dict(metric='area_weighted_discrete_L2',frozen=True,positive_weights_verified=True,area=2.356194490192345,
             stress_floor=1.,displacement_floor=1e-12,quadrature_convergence_verified=True),
        independent_point_audit=dict(completed=True,unresolved_controlling_violation=False),
        refinement_studies=[dict(factor=k,levels=['coarse','medium','fine'],factor_separation_verified=True,nonmonotonic=False) for k in ('radial','angular','geometry')],
        relative_errors=dict(stress_L2=.02,displacement_L2=.01,plastic_radius=.02,dissipation=.02,refinement_response=.02))


def main():
    policy_path=ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json';policy=read(policy_path)
    protected=[ROOT/'docs/elastoplastic_bem/specification.yaml',ROOT/'validation/elastoplastic/P8/gate_status.json']
    before={str(p.relative_to(ROOT)):digest(p) for p in protected}
    assert assess_cylinder(valid(),policy)['status']=='PASS'
    results=[]
    for key in policy['phase_targets']['P8']['cylinder']:
        data=valid();data['relative_errors'][key]*=1.001
        result=assess_cylinder(data,policy);assert result['status']=='FAIL',(key,result)
        results.append(dict(test=key+' boundary',status='PASS'))
    mutations=[('fixed25 only',lambda d:d['samples'].update(metric='fixed25_unweighted')),
        ('missing weights',lambda d:d['samples'].update(positive_weights_verified=False)),
        ('unfrozen points',lambda d:d['samples'].update(frozen=False)),
        ('unverified quadrature',lambda d:d['samples'].update(quadrature_convergence_verified=False)),
        ('invalid metric type',lambda d:d['relative_errors'].update(stress_L2=True)),
        ('negative error',lambda d:d['relative_errors'].update(stress_L2=-.01)),
        ('NaN error',lambda d:d['relative_errors'].update(stress_L2=float('nan'))),
        ('infinite error',lambda d:d['relative_errors'].update(stress_L2=float('inf'))),
        ('oversized integer',lambda d:d['relative_errors'].update(stress_L2=10**10000)),
        ('string error',lambda d:d['relative_errors'].update(stress_L2='0.01')),
        ('invalid levels',lambda d:d['refinement_studies'][0].update(levels=[{},[],None])),
        ('duplicate levels',lambda d:d['refinement_studies'][0].update(levels=['a','a','b'])),
        ('relaxed residual profile',lambda d:d.update(tolerance_profile='srm_candidate')),
        ('strict force violation',lambda d:d['physical_history'][0].update(relative_force_imbalance=1.1683713e-7)),
        ('constitutive violation',lambda d:d['physical_history'][0].update(constitutive_stress_residual=1.1e-8)),
        ('missing history',lambda d:d.pop('physical_history')),
        ('unknown reference conditions',lambda d:d.update(reference_conditions_verified=False)),
        ('two angular levels',lambda d:d['refinement_studies'][1].update(levels=['medium','fine'])),
        ('factor mismatch',lambda d:d['refinement_studies'][0].update(factor_separation_verified=False)),
        ('unreviewed nonmonotonicity',lambda d:d['refinement_studies'][0].update(nonmonotonic=True)),
        ('controlling violation',lambda d:d['independent_point_audit'].update(unresolved_controlling_violation=True))]
    for name,change in mutations:
        data=valid();change(data);result=assess_cylinder(data,policy)
        assert result['status']!='PASS' and not result['release_authorized'],(name,result)
        results.append(dict(test=name,status='PASS',reasons=result['reasons']))
    for phase in ('P9','P10','P13','P19'):
        result=assess_feature(phase,'unsupported',valid(),policy)
        assert result['status']=='NOT_RUN' and not result['release_authorized']
    assert policy['dependency_proposal']['active'] is False
    for status in ('NOT_RUN','SKIPPED_BUDGET'):
        result=assess_cylinder(dict(execution_status=status),policy)
        assert result['status']==status and not result['release_authorized']
    for invalid in (None,[],False):
        assert assess_cylinder(invalid,policy)['status']=='UNDETERMINED'
    for bad_version in (2,4,None):
        try:assess_cylinder(valid(),dict(policy,schema_version=bad_version))
        except ValueError:pass
        else:raise AssertionError('Unsupported policy schema accepted.')
    srm_policy=read(ROOT/'docs/elastoplastic_bem/p8_srm_acceptance_v2.json')
    assert assess_feature('P8','srm',dict(case='Case3',Fs=None),policy,srm_policy)['Fs'] is None
    assert assess_feature('P8','srm',{},policy,srm_policy)['status']=='UNDETERMINED'
    after={str(p.relative_to(ROOT)):digest(p) for p in protected}
    assert before==after
    out=Path(__file__).parent;out.mkdir(parents=True,exist_ok=True)
    (out/'regression.json').write_text(json.dumps(dict(status='PASS',tests=results,protected_hashes=after,
        policy_hash=digest(policy_path),implemented_assessments=['P8/cylinder','P8/SRM via v2'],future_feature_assessments='NOT_RUN',dependencies_activated=False),indent=2)+'\n',encoding='utf-8',newline='\n')


if __name__=='__main__':main()
