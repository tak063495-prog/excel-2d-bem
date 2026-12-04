"""Retry the same rejected load from its verified parent with more Newton iterations."""
import argparse
import json
from pathlib import Path
from threadpoolctl import threadpool_limits
from refine_corner import StrengthReduction


def run(folder,out,iterations):
    def load(name):return json.loads((folder/name).read_text(encoding='utf-8'))
    def write(name,value):(out/name).write_text(json.dumps(value,allow_nan=False),encoding='utf-8')
    failed=load('failure.json')
    if failed['code']!='NONLINEAR_LIMIT':raise ValueError('Expected a rejected Newton iteration limit.')
    model=load('input.json')
    if iterations<=model['nonlinear'].get('maxiter',40):raise ValueError('Increase the iteration budget for this retry.')
    model['nonlinear']['maxiter']=iterations
    out.mkdir(parents=True,exist_ok=False)
    write('input.json',model);write('partition.json',load('partition.json'))
    checkpoint=load('accepted.json');reports=load('physical.json')
    solver=StrengthReduction(model,checkpoint['frames'][0]['strength_factor'])
    state=solver.restore(checkpoint);before=state.fingerprint()
    if failed['accepted_frames']!=len(reports) or before!=checkpoint['fingerprint']:
        raise ValueError('Mismatch between the rejection and its parent.')
    write('retry.json',dict(parent=before,accepted_prefix=len(reports),previous_failure=failed,maxiter=iterations))
    try:
        trial=solver.trial_gravity(failed['gravity'],state)
        candidate=solver.commit(state,trial)
    except Exception as exc:
        if state.fingerprint()!=before:raise RuntimeError('Rejected retry mutated its parent.') from exc
        write('failure.json',dict(code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),error=str(exc),
                                  accepted_frames=len(reports),gravity=failed['gravity'],F=failed['F'],Fs=None))
        raise
    assert candidate.current.strength_factor==failed['F'] and state.fingerprint()==before
    write('accepted.json',candidate.to_dict());write('physical.json',reports+[trial.report])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--iterations',required=True,type=int)
    args=p.parse_args()
    with threadpool_limits(1):run(args.folder,args.out,args.iterations)
