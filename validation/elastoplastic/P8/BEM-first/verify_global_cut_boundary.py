"""Regression of the reproduced line-search window and signed branch witness."""
from relocate_case3 import HERE,read,write,digest


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';first=read(base/'failed_global_tangent/report.json');report=read(base/'global_cut_boundary/report.json')
    assert first['parent_preserved'] and report['parent_preserved'] and first['F']==report['F'] and first['Fs'] is report['Fs'] is None
    assert first['failure']['code']=='LINE_SEARCH_UNRESOLVED' and report['linear_solve_relative_residual']<1e-9
    positive={int(r['cut']):r for r in report['rows'] if r['sign']==1. and r['cut'].isdigit()}
    assert all(not positive[i]['armijo_decrease'] for i in range(24)) and positive[24]['armijo_decrease']
    rows={r['point']:r for r in first['rows']}
    choose=lambda name,sign:next(t for t in rows[name]['tests'] if t['direction']=='newton' and t['sign']==sign and t['h']==1e-5)
    initial=choose('initial',1.);forward=choose('failed',1.);reverse=choose('failed',-1.)
    assert initial['relative_derivative_error']<1e-5 and forward['norm_merit_slope_observed']>0 and reverse['relative_derivative_error']<1e-4
    assert rows['initial']['normalized_trial_principal_gaps'][15]<1e-12 and rows['failed']['normalized_trial_principal_gaps'][15]>1e-9
    assert rows['certified_endpoint']['maximum_residual']<=1e-12
    write(base/'global_cut_boundary/post_trial_regression.json',dict(status='PASS',original_candidates_all_rejected=24,
        first_extra_decreasing_cut=24,linear_relative_residual=report['linear_solve_relative_residual'],
        initial_signed_derivative=initial,failed_forward_derivative=forward,failed_reverse_derivative=reverse,
        hashes={name:digest(base/name/'report.json') for name in ('failed_global_tangent','global_cut_boundary')},
        Fs=None,P8_status='UNDETERMINED',scope='Local cause of this reproduced stopping event: finite search window and active-face transition. More cuts alone are not thereby shown to converge, and no universal stopping or collapse cause is asserted.'))
    print('signed global tangent and line-search window regression PASS',flush=True)


if __name__=='__main__':main()
