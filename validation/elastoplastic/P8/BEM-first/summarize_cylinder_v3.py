"""Preserve old cylinder errors alongside policy-v3 area sample evidence."""
import numpy as np
from cylinder_area_l2 import OUT
from relocate_case3 import HERE,ROOT,read,write,digest
from elasticbem.acceptance_v3 import assess_cylinder


def difference(left,right):
    a,b=(read(p/'fields.json') for p in (left,right))
    assert a['points']==b['points'] and a['weights']==b['weights']
    weight=np.array(b['weights']);values={}
    for name in ('stress','u'):
        x,y=np.array(a[name]),np.array(b[name]);axes=tuple(range(1,x.ndim))
        values[name]=float(np.sqrt(weight@np.sum((x-y)**2,axis=axes))/np.sqrt(weight@np.sum(y**2,axis=axes)))
    return values


def main():
    policy=read(ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json');rows=[]
    names=['cylinder32-corrected','cylinder32-r24','cylinder32-r27','cylinder32-band','cylinder32-band28','cylinder40-band-h0016']
    for name in names:
        folder=OUT/name/'gauss24';report=read(folder/'report.json');original=read(HERE/'refinement'/name/'report.json')
        physical=original['steps']+[original['increment_comparison']['large_increment_physical_checks']]
        samples=read(OUT/'samples24.json');c=report['certified_history']
        evidence=dict(reference_conditions_verified=True,history_verified=True,geometry_coverage_verified=True,
            normal_pressure_verified=True,residual_normalization_verified=True,tolerance_profile='strict',physical_history=physical,
            samples=dict(metric='area_weighted_discrete_L2',frozen=True,positive_weights_verified=bool(np.all(np.array(samples['weights'])>0)),
                area=samples['area'],stress_floor=samples['stress_floor_kPa'],displacement_floor=samples['displacement_floor_m'],
                quadrature_convergence_verified=False),
            independent_point_audit=dict(completed=True,unresolved_controlling_violation=None),
            refinement_studies=[dict(factor=f,levels=[],factor_separation_verified=False,nonmonotonic=None) for f in ('radial','angular','geometry')],
            relative_errors=dict(stress_L2=report['stress_L2'],displacement_L2=report['displacement_L2'],plastic_radius=c['front_error'],
                dissipation=c['relative_error'],refinement_response=None))
        write(folder/'evidence.json',evidence);assessment=assess_cylinder(evidence,policy);assert assessment['status']=='UNDETERMINED'
        rows.append(dict(name=name,fixed25_old=dict(stress=c['stress_error'],displacement=c['displacement_error']),
            area_weighted_new=dict(stress_L2=report['stress_L2'],displacement_L2=report['displacement_L2']),
            plastic_radius=c['front_error'],true_cumulative_dissipation=c['relative_error'],increment_sensitivity=c['increment_sensitivity'],
            strict_physical=c['maximum_physical_checks'],area_sample_maximum=report['maximum_relative_stress'],
            assessment=assessment,report_hash=digest(folder/'report.json')))
    comparisons=[]
    for left,right in zip(names[:2],names[1:3]):
        comparisons.append(dict(coarse=left,fine=right,weighted_field_difference=difference(OUT/left/'gauss24',OUT/right/'gauss24'),
            factor='Radial source levels with support-aligned boundary changes; not independently isolated boundary error.'))
    for left,right in [('cylinder32-band','cylinder32-band28'),('cylinder32-band','cylinder40-band-h0016')]:
        comparisons.append(dict(coarse=left,fine=right,weighted_field_difference=difference(OUT/left/'gauss24',OUT/right/'gauss24'),
            factor='Additional placement/refinement comparison; not a three-level isolated angular study.'))
    quadrature=[dict(order=n,**{k:read(OUT/f'cylinder32-band28/gauss{n}/report.json')[k] for k in ('stress_L2','displacement_L2')}) for n in (12,24,36)]
    write(OUT/'reassessment.json',dict(schema_version=3,status='UNDETERMINED',rows=rows,matched_area_sample_comparisons=comparisons,
        area_quadrature_sensitivity=quadrature,policy_hash=digest(ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json'),
        remaining=['Independent control of radial/angular/boundary geometry errors and systematic three-level studies.',
            'Review area quadrature sensitivity, near-boundary maxima and controlling spatial violations.',
            'P8 footing and all original Case1-4 safety factors remain outside cylinder evidence.'],
        old_gate_preserved=True,main_merge_allowed=False))


if __name__=='__main__':main()
