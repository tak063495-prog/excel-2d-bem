"""Recount saved positive-area norms and retain unresolved v3 evidence."""
import numpy as np
from relocate_case3 import HERE,ROOT,read,write,digest
from cylinder_geometry_audit import OUT
from compare_refinements import checked_state,physical
from elasticbem.acceptance_v3 import assess_cylinder


DEST=HERE.parent.parent/'acceptance_v3/cylinder'


def verify_audit(folder,audit,samples):
    report=read(audit/'report.json');data=read(audit/'fields.json')
    sample_path=samples[report['sample_hash']];sample=read(sample_path)
    assert data['points']==sample['points'] and data['weights']==sample['weights']
    assert report['input_hash']==digest(folder/'input.json') and report['history_hash']==digest(folder/'frames.json')
    raw=read(folder/'frames.json')['frames'];states=[checked_state(s) for s in raw]
    assert states[-1].factors==(.5,.75,.9,1.) and all(b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
    physical(read(folder/'physical.json')+[read(folder/'report.json')['large_increment']['physical']])
    w=np.array(data['weights']);assert np.isfinite(w).all() and np.all(w>0) and np.isclose(w.sum(),3*np.pi/4,rtol=1e-13)
    for name,floor,key in [('stress',sample['stress_floor_kPa'],'stress_L2'),('u',sample['displacement_floor_m'],'displacement_L2')]:
        x=np.array(data[name]);exact=np.array(data['expected_'+name]);assert np.isfinite(x).all() and np.isfinite(exact).all()
        difference=np.sum((x-exact).reshape(len(w),-1)**2,axis=1);norm=np.sum(exact.reshape(len(w),-1)**2,axis=1)
        ratio=np.sqrt(np.average(difference,weights=w))/max(np.sqrt(np.average(norm,weights=w)),floor)
        np.testing.assert_allclose(ratio,report[key],rtol=2e-12,atol=1e-14)
    assert report['scalar_oracle_stress_absolute_difference']<1e-6
    return dict(audit=audit.name,samples=len(w),sample_file=sample_path.name,stress_L2=report['stress_L2'],
        displacement_L2=report['displacement_L2'],point_maximum=report['maximum_relative_stress'],report_sha256=digest(audit/'report.json'))


def difference(left,right):
    a,b=read(left/'fields.json'),read(right/'fields.json');assert a['points']==b['points'] and a['weights']==b['weights']
    w=np.array(a['weights']);result={}
    for name in ('u','stress'):
        x,y=np.array(a[name]),np.array(b[name]);ds=(x-y).reshape(len(w),-1);ys=y.reshape(len(w),-1)
        result[name]=float(np.sqrt(w@np.sum(ds*ds,axis=1))/np.sqrt(w@np.sum(ys*ys,axis=1)))
    return result


def main():
    policy=read(ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json')
    samples={digest(p):p for p in DEST.glob('*.json') if p.name.startswith(('samples','curved_radial_composite_q','curved_factor_radial_q','curved_factor_angular_q','curved_factor_geometry_q'))}
    rows=[]
    for folder in sorted((OUT/'C3').glob('nonlinear_*')):
        audits=[verify_audit(folder,p.parent,samples) for p in sorted(folder.glob('area_*/report.json'))]
        if not audits:continue
        row=dict(name=folder.name,audits=audits)
        if (folder/'independent_work_recount.json').exists():
            work=read(folder/'independent_work_recount.json');row['work']=work
            best=next((a for a in audits if a['audit']=='area_gauss24_batch'),audits[0])
            sample=read(samples[read(folder/best['audit']/'report.json')['sample_hash']])
            evidence=dict(reference_conditions_verified=True,history_verified=True,geometry_coverage_verified=True,normal_pressure_verified=True,
                residual_normalization_verified=True,tolerance_profile='strict',physical_history=read(folder/'physical.json')+[read(folder/'report.json')['large_increment']['physical']],
                samples=dict(metric='area_weighted_discrete_L2',frozen=True,positive_weights_verified=True,area=float(sum(sample['weights'])),
                    stress_floor=sample['stress_floor_kPa'],displacement_floor=sample['displacement_floor_m'],quadrature_convergence_verified=False),
                independent_point_audit=dict(completed=True,unresolved_controlling_violation=None),
                refinement_studies=[dict(factor=f,levels=[],factor_separation_verified=False,nonmonotonic=None) for f in ('radial','angular','geometry')],
                relative_errors=dict(stress_L2=best['stress_L2'],displacement_L2=best['displacement_L2'],plastic_radius=work['front_relative'],
                    dissipation=work['work_relative'],refinement_response=None))
            assessment=assess_cylinder(evidence,policy);assert assessment['status']=='UNDETERMINED' and not assessment['release_authorized']
            row.update(evidence=evidence,assessment=assessment)
        if (folder/'area_gauss24/report.json').exists() and (folder/'area_gauss24_batch/report.json').exists():
            a,b=(read(folder/p/'fields.json') for p in ('area_gauss24','area_gauss24_batch'))
            assert a['points']==b['points'] and a['weights']==b['weights']
            np.testing.assert_allclose(a['u'],b['u'],rtol=1e-10,atol=2e-13)
            np.testing.assert_allclose(a['stress'],b['stress'],rtol=1e-10,atol=1e-8)
            row['pressure_batch_full_field_parity']='PASS'
        if (folder/'area_gauss24/report.json').exists() and (folder/'area_gauss24_actual/report.json').exists():
            a,b=(read(folder/p/'fields.json') for p in ('area_gauss24','area_gauss24_actual'))
            assert a['points']==b['points'] and a['weights']==b['weights']
            np.testing.assert_allclose(a['u'],b['u'],rtol=1e-10,atol=2e-13)
            np.testing.assert_allclose(a['stress'],b['stress'],rtol=1e-10,atol=1e-8)
            row['fresh_actual_vs_unit_basis_reconstruction']='PASS'
        rows.append(row)
    comparisons=[]
    radial=[OUT/f'C3/nonlinear_a16_r{r}_band{n}_fixed_boundary_arc4' for r,n in ((20,16),(24,20),(28,24))]
    for a,b in zip(radial,radial[1:]):
        if all((p/'area_gauss24/report.json').exists() for p in (a,b)):
            comparisons.append(dict(coarse=a.name,fine=b.name,relative_area_field_difference=difference(a/'area_gauss24',b/'area_gauss24')))
    write(DEST/'curved_reassessment.json',dict(schema_version=3,status='UNDETERMINED',data_regression='PASS',rows=rows,
        common_point_radial_differences=comparisons,remaining=['Review quadrature sensitivity and controlling independent point violations.',
        'Complete and review separate radial, angular and geometry studies; no flags inferred from a single successful level.',
        'Original Case1-4 Fs, other P8 geometries, release and main merge remain unconfirmed.'],release_authorized=False,old_gate_preserved=True))
    print('curved area recount and conservative v3 assessment PASS',len(rows),flush=True)


if __name__=='__main__':main()
