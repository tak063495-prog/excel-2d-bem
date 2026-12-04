"""Verify immutable histories and which operators change under P0 relocation."""
import copy
import json
import numpy as np
from threadpoolctl import threadpool_limits
from relocate_case3 import HERE,SupportCell,StrengthReduction
from verify_polynomial_srm import column


def check():
    model=column(0)
    old=StrengthReduction(model,.7)
    moved=copy.deepcopy(model)
    supports=moved['regions'][0]['plastic_support']
    for s in supports:
        c=SupportCell(s['vertices'])
        s['virgin_collocation_point']=(.7*c.center+.3*c.vertices[0]).tolist()
    independent=StrengthReduction(moved,.7)
    cached=StrengthReduction(moved,.7,boundary_bundle=old.problem.boundary_bundle)
    assert cached.problem.A is old.problem.A and cached.problem.lu is old.problem.lu
    for k in ('A','Q','R','L','S'):
        np.testing.assert_allclose(getattr(cached.problem,k),getattr(independent.problem,k),rtol=2e-12,atol=1e-13)
    np.testing.assert_array_equal(old.problem.Q,cached.problem.Q)
    assert np.linalg.norm(old.problem.R-cached.problem.R)>1e-6 and np.linalg.norm(old.problem.L-cached.problem.L)>1e-6
    original=old.initial_state()
    prior=old.commit(original,old.trial_gravity(.5,original))
    signature=prior.fingerprint()
    try:cached.restore(prior.to_dict())
    except ValueError:pass
    else:raise AssertionError('Old material history accepted at different points.')
    assert prior.fingerprint()==signature
    for a in [independent,cached]:
        state=a.initial_state()
        trial=a.trial_gravity(.5,state);state=a.commit(state,trial)
        assert trial.report['physical_checks']['converged']
        assert len(state.current.coupled.plastic_states)==len(supports)
    for kind in ('outside','retained','boundary'):
        invalid=copy.deepcopy(moved)
        cell=invalid['regions'][0]['plastic_support'][0]
        if kind=='outside':cell['virgin_collocation_point']=[20.,20.]
        elif kind=='retained':cell['history_point']=SupportCell(cell['vertices']).center.tolist()
        else:invalid['regions'][0]['material']['E']*=1.1
        try:StrengthReduction(invalid,.7,boundary_bundle=old.problem.boundary_bundle)
        except ValueError:pass
        else:raise AssertionError('Invalid location or changed boundary key accepted.')
    return dict(status='PASS',reused_A_and_LU=True,Q_identical=True,L_change=float(np.linalg.norm(old.problem.L-cached.problem.L)),
                R_change=float(np.linalg.norm(old.problem.R-cached.problem.R)),old_parent_preserved=True)


if __name__=='__main__':
    with threadpool_limits(1):result=check()
    (HERE/'r_adaptivity/operator_regression.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(result)
