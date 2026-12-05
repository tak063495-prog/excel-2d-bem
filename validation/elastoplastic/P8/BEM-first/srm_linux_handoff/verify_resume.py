"""A real serialized-parent restore and continuation against a column oracle."""
import json
from pathlib import Path
import tempfile
import sys
import numpy as np
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent))
from runner import continue_case
from relocate_case3 import write,solver_provenance
from verify_parallel_benchmark import column
from verify_srm_continuation import reference
from elasticbem.strength_reduction import StrengthReduction


def main(output=None):
    out=output or HERE
    if output is not None:out.mkdir(parents=True,exist_ok=False)
    model=column(2.);solver=StrengthReduction(model,.5);state=solver.initial_state()
    for kind,F in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:state,_=solver.advance(kind,F,state)
    raw=state.to_dict();before=json.dumps(raw,sort_keys=True);sandbox=HERE/'test_workspaces';sandbox.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='resume-',dir=sandbox) as temporary:
        root=Path(temporary).resolve();assert root.is_relative_to(sandbox.resolve())
        checkpoint=root/'checkpoint';checkpoint.mkdir();write(checkpoint/'input.json',model)
        for name,data in [('accepted.json',raw),('seed.json',raw),('path.json',[]),('attempts.json',[])]:write(checkpoint/name,data)
        resumed,report=continue_case(checkpoint,root/'output',1,1.)
        _,stress,ep=reference(2.);actual=resumed.current.coupled.plastic_states[0]
        np.testing.assert_allclose(actual.stress,stress,rtol=1e-8,atol=1e-8)
        np.testing.assert_allclose(actual.plastic_strain,ep,rtol=1e-8,atol=1e-10)
        assert resumed.current.strength_factor==2. and report['Fs'] is None and report['additional_accepted']==1
        assert report['restored_parent_fingerprint']==state.fingerprint() and json.dumps(state.to_dict(),sort_keys=True)==before
        assert root.is_relative_to(sandbox.resolve())
    write(out/'resume_regression.json',dict(status='PASS',independent_F=2.,fresh_parent_restored=True,parent_preserved=True,Fs=None,report=report,
        scope='Portable serialized restore/continuation smoke test on the executing platform; no claim of a Linux run before it is performed there.'))
    write(out/'resume_regression_provenance.json',solver_provenance(__file__));print('portable resume smoke regression PASS',flush=True)


if __name__=='__main__':
    import argparse
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path);args=parser.parse_args()
    with threadpool_limits(1):main(args.out)
