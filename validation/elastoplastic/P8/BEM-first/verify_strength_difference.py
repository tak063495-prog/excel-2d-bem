"""Independent strength-control oracle and unchanged-default regression."""
import numpy as np
from relocate_case3 import HERE,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_continuation import displacement_trial
from verify_srm_continuation import reference
from verify_parallel_benchmark import column


def main():
    solver=StrengthReduction(column(2.),.5);state=solver.initial_state()
    for kind,factor in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:state,_=solver.advance(kind,factor,state)
    top,stress,ep=reference(2.);before=state.fingerprint();rows=[];default=None
    for step in (None,1e-5,1e-6,1e-7,1e-8):
        kwargs={} if step is None else dict(strength_difference_step=step)
        trial=displacement_trial(solver,state,'constrained_column',[.37,1.],1,top,**kwargs)
        candidate=solver.commit(state,trial);actual=candidate.current.coupled.plastic_states[0]
        assert abs(candidate.current.strength_factor-2.)/2.<1e-8
        np.testing.assert_allclose(actual.stress,stress,atol=1e-8,rtol=1e-8)
        np.testing.assert_allclose(actual.plastic_strain,ep,atol=1e-10,rtol=1e-8)
        if step is None:default=candidate.fingerprint()
        if step==1e-5:assert candidate.fingerprint()==default
        assert state.fingerprint()==before
        rows.append(dict(step=step,F=candidate.current.strength_factor,report=trial.report))
    guards=[]
    for value in (True,False,0.,-1.,float('nan'),float('inf'),'1e-5',[],None,1e-300,10**10000):
        try:displacement_trial(solver,state,'constrained_column',[.37,1.],1,top,strength_difference_step=value)
        except ValueError:guards.append(type(value).__name__)
        else:raise AssertionError('Invalid or unresolved derivative step accepted.')
        assert state.fingerprint()==before
    out=HERE/'srm_acceptance_v2/branch_trials/strength_difference_regression';out.mkdir(parents=True,exist_ok=True)
    write(out/'report.json',dict(status='PASS',default_fingerprint_unchanged=True,independent_oracle=rows,rejected_types=guards,
        scope='Derivative-step sensitivity control; default, root/physical tolerances and strength law unchanged. No Fs claim.'))
    write(out/'provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
