"""Independent constrained-column oracle and immutable-parent checks."""
import numpy as np
from relocate_case3 import HERE,write,solver_provenance
from verify_parallel_benchmark import column
from verify_srm_continuation import reference
from elasticbem.strength_reduction import StrengthReduction
from branch_probed_strength_trial import trial


def main(output=None):
    out=output or HERE/'srm_acceptance_v2/branch_trials/branch_probed_regression'
    out.mkdir(parents=True,exist_ok=output is None)
    solver=StrengthReduction(column(2.),.5);parent=solver.initial_state()
    for kind,F in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:parent,_=solver.advance(kind,F,parent)
    rows=[]
    for probes in (False,True):
        before=parent.fingerprint();attempt=trial(solver,parent,2.,48,probes);state=solver.commit(parent,attempt)
        _,stress,ep=reference(2.);actual=state.current.coupled.plastic_states[0]
        np.testing.assert_allclose(actual.stress,stress,rtol=1e-8,atol=1e-8);np.testing.assert_allclose(actual.plastic_strain,ep,rtol=1e-8,atol=1e-10)
        assert before==parent.fingerprint()
        try:solver.commit(state,attempt)
        except ValueError:pass
        else:raise AssertionError('Stale parent accepted.')
        rows.append(attempt.report)
    for cuts,flag in [(True,False),(0,False),(65,False),(48,1)]:
        try:trial(solver,parent,2.,cuts,flag)
        except ValueError:pass
        else:raise AssertionError('Invalid controls accepted.')
    write(out/'report.json',dict(status='PASS',independent_oracle_F=2.,rows=rows,parent_preserved=True,stale_parent_rejected=True,invalid_controls_rejected=True))
    write(out/'provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    import argparse
    from pathlib import Path
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path);args=parser.parse_args()
    with threadpool_limits(1):main(args.out)
