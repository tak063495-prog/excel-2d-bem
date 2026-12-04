"""Trust-region retry against an independent constrained-column solution."""
import numpy as np
from relocate_case3 import HERE,write,solver_provenance
from verify_srm_continuation import reference
from verify_parallel_benchmark import column
from elasticbem.strength_reduction import StrengthReduction
from trust_srm_trial import trial


def main():
    solver=StrengthReduction(column(2.),.5);parent=solver.initial_state()
    for kind,factor in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:parent,_=solver.advance(kind,factor,parent)
    before=parent.fingerprint();top,stress,ep=reference(2.)
    attempt=trial(solver,parent,'constrained_column',[.37,1.],1,top);candidate=solver.commit(parent,attempt)
    assert before==parent.fingerprint() and abs(candidate.current.strength_factor-2.)<2e-8
    actual=candidate.current.coupled.plastic_states[0]
    np.testing.assert_allclose(actual.stress,stress,rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(actual.plastic_strain,ep,rtol=1e-8,atol=1e-10)
    try:solver.commit(candidate,attempt)
    except ValueError:pass
    else:raise AssertionError('Stale parent accepted.')
    out=HERE/'srm_acceptance_v2/branch_trials/trust_region_regression';out.mkdir(parents=True,exist_ok=True)
    write(out/'report.json',dict(status='PASS',independent_oracle_F=2.,F=candidate.current.strength_factor,
        physical=attempt.report,parent_preserved=True,stale_parent_rejected=True))
    write(out/'provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
