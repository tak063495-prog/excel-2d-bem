"""Retry the same rejected load from its verified parent with more Newton iterations."""
import argparse
import json
from pathlib import Path
from threadpoolctl import threadpool_limits
from refine_corner import HERE,StrengthReduction,solver_provenance


def run(folder,out,iterations,active=False):
    def load(name):return json.loads((folder/name).read_text(encoding='utf-8'))
    def write(name,value):(out/name).write_text(json.dumps(value,allow_nan=False),encoding='utf-8')
    failed=load('failure.json')
    if failed['code'] not in ('NONLINEAR_LIMIT','LINE_SEARCH_UNRESOLVED','SINGULAR_JACOBIAN'):raise ValueError('Expected a rejected Newton trial.')
    if failed['code']!='NONLINEAR_LIMIT' and not active:raise ValueError('A new search direction is required for this failure.')
    model=load('input.json')
    if iterations<=model['nonlinear'].get('maxiter',40):raise ValueError('Increase the iteration budget for this retry.')
    model['nonlinear']['maxiter']=iterations
    if active:model['nonlinear']['active_globalization']=True
    out.mkdir(parents=True,exist_ok=False)
    write('solver_provenance.json',solver_provenance(__file__))
    write('input.json',model);write('partition.json',load('partition.json'))
    checkpoint=load('accepted.json');reports=load('physical.json')
    solver=StrengthReduction(model,checkpoint['frames'][0]['strength_factor'])
    state=solver.restore(checkpoint);before=state.fingerprint()
    if failed['accepted_frames']!=len(reports) or before!=checkpoint['fingerprint']:
        raise ValueError('Mismatch between the rejection and its parent.')
    write('retry.json',dict(parent=before,accepted_prefix=len(reports),previous_failure=failed,maxiter=iterations,active_globalization=active))
    path=json.loads((HERE/'B1'/(model['regions'][0]['name']+'_corner_witness')/'frames.json').read_text(encoding='utf-8'))
    targets=[(r['strength_factor'],r['gravity_load_factor']) for r in path]
    if targets[:len(reports)]!=[(r['strength_factor'],r['gravity_load_factor']) for r in reports] or targets[len(reports)]!=(failed['F'],failed['gravity']):
        raise ValueError('Retry does not match the published load path.')
    write('accepted.json',checkpoint);write('physical.json',reports)
    for F,g in targets[len(reports):]:
        before=state.fingerprint()
        try:
            trial=solver.trial_gravity(g,state) if g>state.current.coupled.factor else solver.trial_strength(F,state)
            candidate=solver.commit(state,trial)
        except Exception as exc:
            if state.fingerprint()!=before:raise RuntimeError('Rejected retry mutated its parent.') from exc
            write('failure.json',dict(code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),error=str(exc),
                                      accepted_frames=len(reports),gravity=g,F=F,Fs=None))
            raise
        assert (candidate.current.strength_factor,candidate.current.coupled.factor)==(F,g) and state.fingerprint()==before
        state=candidate;reports.append(trial.report)
        write('accepted.json',state.to_dict());write('physical.json',reports)
        print(f'Accepted gravity={g} F={F}',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--iterations',required=True,type=int)
    p.add_argument('--active-globalization',action='store_true')
    args=p.parse_args()
    with threadpool_limits(1):run(args.folder,args.out,args.iterations,args.active_globalization)
