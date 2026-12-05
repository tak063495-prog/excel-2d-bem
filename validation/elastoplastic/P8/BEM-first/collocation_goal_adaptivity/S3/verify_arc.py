"""Independent fold and constrained-column tests for the experimental arc solver."""
import argparse
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[6]
sys.path.insert(0,str(ROOT/"source/elastic_bem_unified"))
from elasticbem.elastoplastic import NonlinearError
from elasticbem.strength_reduction import StrengthReduction
from verify_srm_continuation import reference, run as displacement_oracle
from verify_parallel_benchmark import column
from pseudo_arclength import arc_trial, correct


def fold():
    def evaluate(y,jacobian):
        x,F=y
        value=np.array([x*x+F-1.])
        return (value,np.array([[2*x,1.]])) if jacobian else value
    previous=np.array([-.2,.96])
    current=np.array([-.1,.99])
    roots=[]
    for _ in range(4):
        y, detail=correct(evaluate,previous,current,.075,1e-12,20)
        assert y[0]>current[0]
        assert abs(evaluate(y,False)[0])<=1e-12
        roots.append(y.tolist())
        previous,current=current,y
    assert roots[-1][0]>0 and roots[-1][1]<max(x[1] for x in roots)
    return roots


def verify_column():
    prior=displacement_oracle()["accepted"]
    solver=StrengthReduction(column(2.),.5)
    parent=solver.restore(prior)
    fingerprint=parent.fingerprint()
    trial=arc_trial(solver,parent,.05)
    assert parent.fingerprint()==fingerprint
    solved=solver.commit(parent,trial)
    F=solved.current.strength_factor
    assert F>4.
    expected_u,expected_stress,expected_plastic=reference(F)
    from elasticbem.srm_continuation import boundary_control
    row,_=boundary_control(solver.problem,"constrained_column",[.37,1.],1)
    measured=solver.problem.length*(row@solved.current.coupled.boundary_unknown)
    state=solved.current.coupled.plastic_states[0]
    np.testing.assert_allclose([measured],[expected_u],atol=1e-10)
    np.testing.assert_allclose(state.stress,expected_stress,atol=1e-8)
    np.testing.assert_allclose(state.plastic_strain,expected_plastic,atol=1e-10)
    assert solver.restore(solved.to_dict()).fingerprint()==solved.fingerprint()
    original=solver.problem.certify

    def corrupt(candidate):
        return {**original(candidate),"relative_force_imbalance":1.1e-7}

    with patch.object(solver.problem,"certify",side_effect=corrupt):
        try:
            arc_trial(solver,parent,.05)
        except NonlinearError as error:
            assert error.code=="ARC_PHYSICAL_RESIDUAL_UNMET"
        else:
            raise AssertionError("The physical gate was bypassed")
    assert parent.fingerprint()==fingerprint
    try:
        solver.commit(solved,trial)
    except ValueError:
        pass
    else:
        raise AssertionError("Stale trial entered the accepted history")
    return dict(F=F,displacement_error_m=abs(measured-expected_u),
                stress_error_kPa=float(np.max(abs(state.stress-expected_stress))),
                failed_certification_rejected=True, stale_trial_rejected=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    with threadpool_limits(1):
        result=dict(status="PASS",fold=fold(),column=verify_column())
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
