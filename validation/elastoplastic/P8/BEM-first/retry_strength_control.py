"""Compare direct strength steps from the identical stalled-control parent."""
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_continuation import boundary_control


def main(active=False):
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';model=read(base/'input.json');raw=read(base/'accepted.json')
    if active:model['nonlinear']['active_globalization']=True
    control=read(base/'report.json')['failure']['detail']['control'];out=base/('active_strength_control' if active else 'direct_strength_control');out.mkdir(parents=True,exist_ok=False)
    write(out/'input.json',model)
    write(out/'provenance.json',solver_provenance(__file__))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw);p=solver.problem
    row,_=boundary_control(p,control['region'],control['point'],control['component']);u0=p.length*float(row@parent.current.coupled.boundary_unknown)
    rows=[]
    for increment in (1e-4,1e-3,5e-3):
        before=parent.fingerprint();target=parent.current.strength_factor+increment
        try:
            trial=solver.trial_strength(target,parent);candidate=solver.commit(parent,trial)
            u1=p.length*float(row@candidate.current.coupled.boundary_unknown)
            result=dict(status='ACCEPTED_EQUILIBRIUM_ONLY',F=target,increment=increment,original_control_displacement=u1,
                change_original_control=u1-u0,physical=trial.report,Fs=None)
            write(out/f'candidate_delta{increment:g}.json',candidate.to_dict())
        except Exception as exc:
            result=dict(status='UNDETERMINED',F=target,increment=increment,code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),Fs=None)
        assert parent.fingerprint()==before
        result['parent_preserved']=True;rows.append(result)
        write(out/'report.json',dict(status='DIAGNOSTIC_ONLY',parent_F=parent.current.strength_factor,
            original_control_displacement=u0,unresolved_displacement_target=control['target'],rows=rows,Fs=None))
        print(increment,result['status'],result.get('code'),flush=True)


if __name__=='__main__':
    import argparse
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--active',action='store_true');args=parser.parse_args()
    with threadpool_limits(1):main(args.active)
