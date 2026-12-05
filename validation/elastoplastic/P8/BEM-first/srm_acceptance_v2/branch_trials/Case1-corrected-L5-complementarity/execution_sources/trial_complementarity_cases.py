"""Original Case1/2/4 paths: normal strength trials and same-target KKT retries."""
import argparse
from relocate_case3 import HERE,read,write,digest,solver_provenance
from complementarity_strength_trial import trial
from elasticbem.strength_reduction import StrengthReduction


def main(case,steps):
    base=HERE/f'refinement/Case{case}-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    out=HERE/f'srm_acceptance_v2/branch_trials/Case{case}-corrected-L5-complementarity';out.mkdir(parents=True,exist_ok=False)
    write(out/'input.json',model);write(out/'seed.json',raw)
    write(out/'provenance.json',dict(**solver_provenance(__file__),input_sha256=digest(base/'input.json'),
        seed_sha256=digest(base/'accepted.json'),helper_LF_sha256=digest(HERE/'complementarity_strength_trial.py')))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);state=solver.restore(raw)
    increment={1:.05,2:.1,4:.2}[case];rows=[];failures=[]
    for _ in range(steps):
        target=state.current.strength_factor+increment;before=state.fingerprint();ordinary_failure=None
        try:
            attempt=solver.trial_strength(target,state);method='original'
        except Exception as exc:
            assert state.fingerprint()==before
            ordinary_failure=dict(code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True)
            try:attempt=trial(solver,state,target);method='complementarity'
            except Exception as second:
                assert state.fingerprint()==before
                failures.append(dict(F=target,increment=increment,ordinary=ordinary_failure,
                    complementarity=dict(code=getattr(second,'code',type(second).__name__),error=str(second),detail=getattr(second,'report',{})),parent_preserved=True))
                write(out/'attempts.json',failures);increment/=2
                print(case,target,'UNDETERMINED',flush=True)
                if increment<1e-4:break
                continue
        state=solver.commit(state,attempt)
        rows.append(dict(F=target,increment=increment,method=method,ordinary_failure=ordinary_failure,detail=attempt.report))
        write(out/'accepted.json',state.to_dict());write(out/'path.json',rows)
        print(case,target,'ACCEPTED_EQUILIBRIUM_ONLY',method,flush=True)
    write(out/'report.json',dict(status='UNDETERMINED',Fs=None,accepted_steps=len(rows),last_accepted_F=state.current.strength_factor,
        attempts=len(failures),trial_budget=steps,scope='Connected original-material fixed-strength equilibria only. Nonconvergence, last equilibrium and budget exhaustion do not establish Fs or an Fs interval.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--case',type=int,choices=[1,2,4],required=True);parser.add_argument('--steps',type=int,default=12);args=parser.parse_args()
    if not 1<=args.steps<=30:raise ValueError('Bounded positive trial budget required.')
    with threadpool_limits(1):main(args.case,args.steps)
