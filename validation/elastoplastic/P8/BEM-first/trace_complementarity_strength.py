"""Connected strict fixed-strength trials; no failure is classified as Fs."""
import argparse
from relocate_case3 import HERE,read,write,solver_provenance,digest
from complementarity_strength_trial import trial
from elasticbem.strength_reduction import StrengthReduction


def main(steps):
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5'
    model=read(base/'input.json');seed=base/'complementarity_retry/candidate.json'
    raw=read(seed);out=base/'complementarity_connected';out.mkdir(parents=True,exist_ok=False)
    write(out/'input.json',model);write(out/'seed.json',raw)
    write(out/'provenance.json',dict(**solver_provenance(__file__),seed_sha256=digest(seed),
        helper_LF_sha256=digest(HERE/'complementarity_strength_trial.py')))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);state=solver.restore(raw)
    increment=.01;rows=[];attempts=[];failure=None
    for _ in range(steps):
        target=state.current.strength_factor+increment;before=state.fingerprint()
        try:
            attempt=trial(solver,state,target);state=solver.commit(state,attempt)
            rows.append(dict(F=target,increment=increment,detail=attempt.report))
            write(out/'accepted.json',state.to_dict());write(out/'path.json',rows)
            print(target,'ACCEPTED_EQUILIBRIUM_ONLY',flush=True)
            increment=min(.05,increment*1.5)
        except Exception as exc:
            assert state.fingerprint()==before
            failure=dict(F=target,increment=increment,code=getattr(exc,'code',type(exc).__name__),
                error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True)
            attempts.append(failure);write(out/'attempts.json',attempts);increment/=2
            if increment<1e-4:break
    write(out/'report.json',dict(status='UNDETERMINED',Fs=None,accepted_steps=len(rows),
        last_accepted_F=state.current.strength_factor,failure=failure,trial_budget=steps,
        scope='Connected certified fixed-strength equilibria; no independent collapse or Fs certification.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--steps',type=int,default=12);args=parser.parse_args()
    if not 1<=args.steps<=30:raise ValueError('Bounded positive trial budget required.')
    with threadpool_limits(1):main(args.steps)
