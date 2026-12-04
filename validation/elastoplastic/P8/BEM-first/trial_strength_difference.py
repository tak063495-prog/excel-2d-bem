"""Retry the identical frozen SRM parent/control with derivative steps only."""
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_continuation import displacement_trial


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5'
    model=read(base/'input.json');raw=read(base/'accepted.json');old=read(base/'report.json')
    control=old['failure']['detail']['control'];out=base/'strength_difference_sensitivity'
    out.mkdir(parents=True,exist_ok=False);write(out/'provenance.json',solver_provenance(__file__))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw);rows=[]
    for step in (1e-5,1e-6,1e-7,1e-8):
        before=parent.fingerprint()
        try:
            trial=displacement_trial(solver,parent,control['region'],control['point'],control['component'],control['target'],strength_difference_step=step)
            candidate=solver.commit(parent,trial)
            row=dict(step=step,status='ACCEPTED_EQUILIBRIUM_ONLY',F=candidate.current.strength_factor,report=trial.report,Fs=None)
            write(out/f'candidate_{step:g}.json',candidate.to_dict())
        except Exception as exc:
            row=dict(step=step,status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),Fs=None)
        assert parent.fingerprint()==before
        row['parent_preserved']=True;rows.append(row);write(out/'report.json',dict(status='DIAGNOSTIC_ONLY',control=control,rows=rows,Fs=None))
        print(step,row['status'],row.get('code'),flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
