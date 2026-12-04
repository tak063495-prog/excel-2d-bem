"""Replay the published corner-witness load prefix on a graded virgin partition."""
import argparse
import hashlib,json
from pathlib import Path
import sys

from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "source/elastic_bem_unified"))
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.benchmarks import slope_case,corner_partition,split_virgin_support
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction

HERE = Path(__file__).resolve().parent


def run(case, levels, out, batch=False, fixed_boundary=False,core_radius=0.,training=None,bulk_levels=1,boundary_h=.5):
    out.mkdir(parents=True, exist_ok=False)
    def save(name, data):
        (out/name).write_text(json.dumps(data, allow_nan=False), encoding='utf-8')
    manifest = json.loads((ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    baseline = HERE / 'B1' / f'Case{case}_corner_witness'
    path = json.loads((baseline/'frames.json').read_text(encoding='utf-8'))
    model = slope_case(manifest, f'Case{case}', boundary_h=1e6, support_h=2. if case == 3 else 4.)
    region = model['regions'][0]
    coarse=region['plastic_support']
    specs=corner_partition(coarse,levels,core_radius=core_radius)
    marked=[]
    if training is not None:
        audit=json.loads((training/'report.json').read_text(encoding='utf-8'))
        prov=json.loads((training/'provenance.json').read_text(encoding='utf-8'))
        base=Path(prov['input_folder'])
        for name,digest in prov['input_hashes'].items():
            assert hashlib.sha256((base/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest
        old=json.loads((base/'input.json').read_text(encoding='utf-8'))['regions'][0]
        assert audit['sample_set']=='training' and audit['case']==case and audit['replayed_frames']==len(path)
        assert [s['vertices'] for s in coarse]==[s['vertices'] for s in old['plastic_support']]
        assert len(coarse)==len(audit['cell_indicators'])
        marked=[s['id'] for s,error in zip(coarse,audit['cell_indicators']) if error>.005]
        amended=[]
        for spec in specs:
            parts=[spec]
            if spec['id'] in marked:
                for _ in range(bulk_levels):parts=[child for p in parts for child in split_virgin_support(p)]
            amended.extend(parts)
        specs=amended
    region['plastic_support']=specs
    partition = validate_polygon_partition(manifest['vertices'], [SupportCell(s['vertices']) for s in region['plastic_support']])
    if fixed_boundary:
        folder=HERE.parent/'Case3_typed_continuation' if case==3 else HERE/f'B1/Case{case}_aligned_h05'
        original=json.loads((folder/'input.json').read_text(encoding='utf-8'))
        original['regions'][0]['plastic_support']=region['plastic_support']
        model=original
    else:
        model = support_aligned_boundary(model, boundary_h, 3.)
    if batch:model['nonlinear']['batch_far_fields']=True
    model['nonlinear']['partition_source_fallback']=True
    save('input.json', model)
    save('partition.json', dict(levels=levels,core_radius=core_radius,bulk_levels=bulk_levels,marked_coarse_cells=marked,
                                training=str(training) if training else None, **partition))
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
    parser.add_argument('--boundary-h',type=float,default=.5)
    parser.add_argument('--core-radius',type=float,default=0.)
    parser.add_argument('--training',type=Path)
    parser.add_argument('--bulk-levels',choices=[1,2],type=int,default=1)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.case,args.levels,args.out,args.batch_far_fields,args.fixed_boundary,args.core_radius,args.training,args.bulk_levels,args.boundary_h)
