"""Replay the published corner-witness load prefix on a graded virgin partition."""
import argparse
import json
from pathlib import Path
import sys

from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "source/elastic_bem_unified"))
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.benchmarks import slope_case,corner_partition
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction

HERE = Path(__file__).resolve().parent


def run(case, levels, out, batch=False, fixed_boundary=False):
    out.mkdir(parents=True, exist_ok=False)
    def save(name, data):
        (out/name).write_text(json.dumps(data, allow_nan=False), encoding='utf-8')
    manifest = json.loads((ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    baseline = HERE / 'B1' / f'Case{case}_corner_witness'
    path = json.loads((baseline/'frames.json').read_text(encoding='utf-8'))
    model = slope_case(manifest, f'Case{case}', boundary_h=1e6, support_h=2. if case == 3 else 4.)
    region = model['regions'][0]
    region['plastic_support'] = corner_partition(region['plastic_support'], levels)
    partition = validate_polygon_partition(manifest['vertices'], [SupportCell(s['vertices']) for s in region['plastic_support']])
    if fixed_boundary:
        folder=HERE.parent/'Case3_typed_continuation' if case==3 else HERE/f'B1/Case{case}_aligned_h05'
        original=json.loads((folder/'input.json').read_text(encoding='utf-8'))
        original['regions'][0]['plastic_support']=region['plastic_support']
        model=original
    else:
        model = support_aligned_boundary(model, .5, 3.)
    if batch:model['nonlinear']['batch_far_fields']=True
    model['nonlinear']['partition_source_fallback']=True
    save('input.json', model)
    save('partition.json', dict(levels=levels, **partition))
    solver = StrengthReduction(model, path[0]['strength_factor'])
    state = solver.initial_state()
    reports = []
    for frame in path:
        f, g = frame['strength_factor'], frame['gravity_load_factor']
        try:
            trial = solver.trial_gravity(g,state) if g > state.current.coupled.factor else solver.trial_strength(f,state)
        except Exception as exc:
            save('failure.json',dict(code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),
                                     gravity=g,F=f,accepted_frames=len(state.frames)-1,error=str(exc),Fs=None))
            raise
        state = solver.commit(state, trial)
        if (state.current.strength_factor, state.current.coupled.factor) != (f,g):
            raise RuntimeError('Replay diverged from the original load prefix.')
        reports.append(trial.report)
        save('accepted.json', state.to_dict())
        save('physical.json', reports)
        print(f'Case{case} accepted gravity={g} F={f}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=int, choices=range(1,5))
    parser.add_argument('--levels', type=int, required=True, choices=range(1,9))
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--batch-far-fields',action='store_true')
    parser.add_argument('--fixed-boundary',action='store_true')
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.case, args.levels, args.out, args.batch_far_fields,args.fixed_boundary)
