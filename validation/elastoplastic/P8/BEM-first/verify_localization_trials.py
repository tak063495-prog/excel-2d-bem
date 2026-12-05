"""Recount saved controlled histories, rejected trials, and independent replay."""
import numpy as np
from localization_diagnostics import OUT,read,write,digest
from compare_refinements import checked_state,physical
from elasticbem.benchmark_history import plastic_work_increment
from elasticbem.plastic_support import SupportCell


def compare(left,right):
    a=read(left/'frames.json')['frames'];b=read(right/'frames.json')['frames']
    assert len(a)==len(b)
    rows=[]
    for x,y in zip(a,b):
        x=checked_state(x);y=checked_state(y);assert x.factors==y.factors
        row=dict(factors=x.factors)
        for key in ('boundary_unknown','stress','plastic_strain'):
            u=np.asarray(x.boundary_unknown if key=='boundary_unknown' else [getattr(s,key) for s in x.plastic_states])
            v=np.asarray(y.boundary_unknown if key=='boundary_unknown' else [getattr(s,key) for s in y.plastic_states])
            error=float(np.linalg.norm(u-v)/max(np.linalg.norm(u),1e-20))
            assert error<=1e-6,(key,error)
            row[key]=error
        rows.append(row)
    cells=[SupportCell(s['vertices']) for s in read(left/'input.json')['regions'][0]['plastic_support']]
    work=[]
    for frames in (a,b):
        states=[checked_state(f) for f in frames]
        work.append([plastic_work_increment(cells,x.plastic_states,y.plastic_states) for x,y in zip(states,states[1:])])
    np.testing.assert_allclose(*work,rtol=1e-6,atol=1e-10)
    return dict(rows=rows,work=work,input_hashes=[digest(p/'input.json') for p in (left,right)])


def main():
    original=OUT/'L2/original';mixed=OUT/'L3/Case3-physical-multipliers'
    same=compare(original,mixed)
    reference=read(original/'holdout/frames.json');replay=read(OUT/'L2/probe_default_replay/frames.json')
    assert reference==replay,'Default physical independent replay changed.'
    related=[]
    for name in ('related_Case1','related_Case2','related','related_Case4'):
        folder=OUT/'L2'/name;report=read(folder/'report.json');audit=read(folder/'holdout/report.json')
        assert report['status']=='ACCEPTED_PATH' and report['Fs'] is None
        assert audit['complete_accepted_path_replayed'] and audit['replayed_frames']==report['accepted']
        related.append(dict(case=name,accepted=report['accepted'],independent_maximum=audit['maximum_relative_error']))
    legacy=[]
    for name in ('legacy-original','legacy-multiplier'):
        folder=OUT/'L3'/name;report=read(folder/'report.json');failure=report['failure']
        assert report['accepted']==5 and report['Fs'] is None
        assert failure['gravity']==.85 and failure['parent_preserved'] and failure['code']=='LINE_SEARCH_UNRESOLVED'
        checks=physical(report['physical_reports'])
        legacy.append(dict(name=name,physical=checks,failed_gravity=.85,Fs=None,
                           last_nonlinear_residual=failure['detail']['residual_history'][-1]))
    oversampled=[]
    for ratio in (1,2,3):
        for suffix in ('','-coefficients'):
            folder=OUT/f'L4/Case3-ratio{ratio}{suffix}';report=read(folder/'report.json')
            assert report['Fs'] is None
            checks=physical(report['physical'])
            f=report['failure']
            if ratio==1:assert report['accepted']==5 and f is None
            else:assert report['accepted']==3 and f['gravity']==.75 and f['parent_preserved']
            oversampled.append(dict(name=folder.name,accepted=report['accepted'],physical=checks,
                failure_code=None if f is None else f['code'],failure_metrics=None if f is None else
                {k:v for k,v in f['detail'].items() if k in ('maximum_residual','constitutive_stress_residual')}))
    physical_mixed=physical(read(mixed/'physical.json'))
    counts=[r['linear'][-1]['unknowns'] for r in read(mixed/'physical.json') if r['linear']]
    all_counts=[step['unknowns'] for report in read(mixed/'physical.json') for step in report['linear']]
    write(OUT/'post_trial_regression.json',dict(status='PASS',same_discrete_history=same,
        default_independent_replay_unchanged=True,related_controls=related,legacy_stop_reproduced=legacy,
        oversampling=oversampled,physical_multiplier_checks=physical_mixed,multiplier_last_step_unknowns=counts,
        multiplier_all_newton_unknowns=all_counts,
        interpretation='Controlled regression passed. P8, global stopping cause, and all Case safety factors remain UNDETERMINED.'))


if __name__=='__main__':main()
