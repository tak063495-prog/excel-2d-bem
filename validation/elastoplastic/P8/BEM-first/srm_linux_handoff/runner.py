"""Resume only committed SRM parents, into a new output directory."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
BENCH=HERE.parent
REPO=HERE.parents[4]
sys.path.insert(0,str(BENCH))
from relocate_case3 import read,write,digest,solver_provenance
from verify_srm_exploration import checked_srm
from elasticbem.strength_reduction import StrengthReduction,_positive
from complementarity_strength_trial import trial as complementarity_trial
from branch_probed_strength_trial import trial as branch_trial


def confined(root,name):
    path=(root/name).resolve()
    if not path.is_relative_to(root.resolve()):raise ValueError('Checkpoint path escapes the handoff folder.')
    return path


def validate_case(folder):
    model=read(folder/'input.json');raw=read(folder/'accepted.json');seed=read(folder/'seed.json')
    state=checked_srm(raw);checked_srm(seed);rows=read(folder/'path.json');attempts=read(folder/'attempts.json')
    assert raw['frames'][:len(seed['frames'])]==seed['frames']
    assert len(raw['frames'])-len(seed['frames'])==len(rows)
    assert all(f['strength_factor']==r['F'] for f,r in zip(raw['frames'][len(seed['frames']):],rows))
    identity=copy.deepcopy(model);identity.pop('nonlinear',None);identity.pop('load_steps',None)
    signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert all(f.coupled.signature==signature for f in state.frames)
    for row in rows:
        detail=row['detail'];assert detail['converged'] and detail['parent_preserved']
        checks=detail['physical_checks']
        for key,limit in [('boundary_residual',1e-8),('constitutive_stress_residual',1e-8),('local_state_residual',1e-8),('relative_force_imbalance',1e-7)]:
            assert 0<=checks[key]<=limit
        if 'maximum_original_return_residual' in detail:assert 0<=detail['maximum_original_return_residual']<=1e-12
        else:assert 0<=checks['residual_history'][-1]<=1e-12
    assert all(a['parent_preserved'] for a in attempts)
    return model,raw,rows,attempts


def continue_case(folder,out,budget,increment):
    if type(budget) is not int or not 1<=budget<=30:raise ValueError('A bounded positive integer trial budget is required.')
    increment=_positive(increment)
    model,raw,rows,attempts=validate_case(folder)
    out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model);write(out/'seed.json',read(folder/'seed.json'))
    write(out/'accepted.json',raw);write(out/'path.json',rows);write(out/'attempts.json',attempts)
    write(out/'provenance.json',dict(**solver_provenance(__file__),checkpoint_hash=digest(folder/'accepted.json'),
        helper_hash=digest(BENCH/'complementarity_strength_trial.py'),scope='Linux handoff; in-flight iterations restart from a committed parent.'))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);state=solver.restore(raw)
    restored=state.fingerprint();new_rows=[];new_failures=[]
    for _ in range(budget):
        target=state.current.strength_factor+increment;before=state.fingerprint();ordinary_failure=None
        try:attempt=solver.trial_strength(target,state);method='original'
        except Exception as exc:
            assert state.fingerprint()==before
            ordinary_failure=dict(code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True)
            try:attempt=complementarity_trial(solver,state,target);method='complementarity'
            except Exception as second:
                assert state.fingerprint()==before
                row=dict(F=target,increment=increment,ordinary=ordinary_failure,
                    complementarity=dict(code=getattr(second,'code',type(second).__name__),error=str(second),detail=getattr(second,'report',{})),parent_preserved=True)
                attempts.append(row);new_failures.append(row);write(out/'attempts.json',attempts);increment/=2
                print(target,'UNDETERMINED',flush=True)
                if increment<1e-4:break
                continue
        state=solver.commit(state,attempt);row=dict(F=target,increment=increment,method=method,ordinary_failure=ordinary_failure,detail=attempt.report)
        rows.append(row);new_rows.append(row);write(out/'accepted.json',state.to_dict());write(out/'path.json',rows)
        print(target,'ACCEPTED_EQUILIBRIUM_ONLY',method,flush=True)
    report=dict(status='UNDETERMINED',Fs=None,accepted_steps=len(rows),last_accepted_F=state.current.strength_factor,
        additional_accepted=len(new_rows),additional_failures=len(new_failures),restored_parent_fingerprint=restored,
        resumed_trials=budget,completed_trials=len(rows)+len(attempts),next_increment=increment,
        scope='Original-material equilibrium continuation only. A last equilibrium, failed trial or finite budget is not Fs or an Fs interval.')
    write(out/'report.json',report);return state,report


def resume_branch(folder,out,parameters):
    model=read(folder/'input.json');raw=read(folder/'parent.json');checked_srm(raw)
    out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model);write(out/'parent.json',raw)
    write(out/'provenance.json',dict(**solver_provenance(__file__),parent_hash=digest(folder/'parent.json'),helper_hash=digest(BENCH/'branch_probed_strength_trial.py')))
    solver=StrengthReduction(model,raw['frames'][0]['strength_factor']);parent=solver.restore(raw);before=parent.fingerprint()
    try:
        attempt=branch_trial(solver,parent,parameters['F'],parameters['max_cuts'],parameters['probe_branches'])
        candidate=solver.commit(parent,attempt);write(out/'accepted.json',candidate.to_dict())
        result=dict(status='ACCEPTED_EQUILIBRIUM_ONLY',detail=attempt.report,Fs=None)
    except Exception as exc:result=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),Fs=None)
    assert parent.fingerprint()==before;result['parent_preserved']=True;write(out/'report.json',result)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--job',choices=['case2','case4','branch_probes']);parser.add_argument('--out',type=Path);parser.add_argument('--list',action='store_true');args=parser.parse_args()
    manifest=read(HERE/'manifest.json')
    if args.list:
        for name,job in manifest['jobs'].items():print(name,job['protocol_status'],job.get('remaining_trials'))
        return
    if not args.job or args.out is None:parser.error('Provide --job and a new --out directory, or use --list.')
    from verify_handoff import verify
    verify();job=manifest['jobs'][args.job];folder=confined(HERE,job['checkpoint'])
    if job['kind']=='case_continuation':continue_case(folder,args.out,job['remaining_trials'],job['next_increment'])
    else:resume_branch(folder,args.out,job['parameters'])


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
