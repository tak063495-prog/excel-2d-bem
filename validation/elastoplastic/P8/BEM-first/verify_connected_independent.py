"""Preserve independent failure evidence and its unchanged reference prefix."""
import numpy as np
from relocate_case3 import HERE,read,write,digest
from compare_refinements import yield_witness


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5/complementarity_connected';old=HERE/'refinement/Case3-corrected-L5/holdout'
    report=read(base/'holdout/report.json');frames=read(base/'holdout/frames.json');before=read(old/'frames.json');model=read(base/'input.json')
    assert report['replayed_frames']==len(frames)==19 and report['complete_accepted_path_replayed'] and report['parent_preserved'] and report['Fs'] is None
    assert report['points']==read(old/'report.json')['points'] and len(report['points'])==50
    path=lambda rows:[(f['step'],f['strength_factor'],f['gravity_load_factor']) for f in rows]
    assert path(before)==path(frames[:len(before)])
    differences={}
    for key in ('stress','displacement','independent_plastic_strain','relative_errors'):
        a=np.array([f[key] for f in before]);b=np.array([f[key] for f in frames[:len(before)]])
        np.testing.assert_allclose(a,b,rtol=1e-12,atol=1e-12);differences[key]=float(abs(a-b).max())
    errors=np.array([f['relative_errors'] for f in frames]);step,point=np.unravel_index(errors.argmax(),errors.shape)
    assert np.isfinite(errors).all() and errors.min()>=0
    np.testing.assert_allclose(errors.max(),report['maximum_relative_error'],rtol=0,atol=1e-14)
    result=dict(status='PASS',full_replay=len(frames),original_independent_prefix_numerically_preserved=True,prefix_maximum_absolute_differences=differences,
        maximum_indicator=float(errors.max()),worst_step=frames[step]['step'],worst_F=frames[step]['strength_factor'],worst_point=report['points'][point],
        selected_counts_over_1_5_10_percent=[int((errors[step]>v).sum()) for v in (.01,.05,.1)],
        domain_point_maximum=float(errors[:,23:].max()),domain_points_over_1_percent_at_worst_step=int((errors[step,23:]>.01).sum()),
        direct_yield_witness=yield_witness(frames,report['points'],model['regions'][0]['material']),
        input_hash=digest(base/'input.json'),history_hash=digest(base/'accepted.json'),replay_hash=digest(base/'holdout/frames.json'),
        Fs=None,P8_status='UNDETERMINED',scope='Regression of failed spatial evidence. Selected counts are not area fractions; diagnostic point thresholds do not alone certify or reject Fs.')
    write(base/'holdout/post_trial_regression.json',result)
    print('independent connected-path regression PASS; domain maximum',result['domain_point_maximum'],
        'violating domain samples',result['domain_points_over_1_percent_at_worst_step'],flush=True)


if __name__=='__main__':main()
