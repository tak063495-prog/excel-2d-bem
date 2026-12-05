"""Single controlled local-flow initialization trial from the old Case3 parent."""
from relocate_case3 import HERE,read,write,digest,solver_provenance
from elasticbem.strength_reduction import StrengthReduction
from complementarity_strength_trial import trial


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';raw=read(base/'accepted.json');out=base/'warm_complementarity_retry';out.mkdir(parents=True,exist_ok=False)
    write(out/'provenance.json',dict(**solver_provenance(__file__),parent_hash=digest(base/'accepted.json'),input_hash=digest(base/'input.json'),helper_hash=digest(HERE/'complementarity_strength_trial.py')))
    solver=StrengthReduction(read(base/'input.json'),raw['frames'][0]['strength_factor']);parent=solver.restore(raw);before=parent.fingerprint();target=parent.current.strength_factor+.001
    try:
        attempt=trial(solver,parent,target,warm_start=True);state=solver.commit(parent,attempt);write(out/'accepted.json',state.to_dict())
        result=dict(status='ACCEPTED_EQUILIBRIUM_ONLY',detail=attempt.report,Fs=None)
    except Exception as exc:result=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),Fs=None)
    assert parent.fingerprint()==before;result['parent_preserved']=True;write(out/'report.json',result);print(result['status'],result.get('code'),flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
