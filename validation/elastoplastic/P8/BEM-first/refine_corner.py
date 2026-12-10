"""Replay the published corner-witness load prefix on a graded virgin partition."""
import argparse
import hashlib,json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "source/elastic_bem_unified"))
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.benchmarks import slope_case,corner_partition,split_virgin_support
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction

HERE = Path(__file__).resolve().parent


def solver_provenance(driver):
    files={Path(driver).resolve(),Path(__file__).resolve(),*(ROOT/'source/elastic_bem_unified/elasticbem').glob('*.py')}
    return dict(head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),command=sys.argv,
                python=sys.version,numpy=np.__version__,platform=platform.platform(),
                source_LF_sha256={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in sorted(files)})


def corner_fan(specs, levels):
    """Tile corner-adjacent convex cells by angular sectors and graded radial layers."""
    if type(levels) is not int or not 1<=levels<=8:raise ValueError('Expected one to eight radial grading levels.')
    corner=np.array([16.,4.])
    result=[]
    for spec in specs:
        if spec.get('degree',0)!=0:raise ValueError('Fan subdivision requires virgin piecewise-constant supports.')
        vertices=np.asarray(spec['vertices'])
        origin=int(np.argmin(np.linalg.norm(vertices-corner,axis=1)))
        if np.linalg.norm(vertices[origin]-corner)>1e-10:
            result.append(spec)
            continue
        outer=np.roll(vertices,-origin,axis=0)[1:]-corner
        for edge,(a,b) in enumerate(zip(outer,outer[1:])):
            determinant=a[0]*b[1]-a[1]*b[0]
            angle=np.arctan2(determinant,a@b)
            if not 0<angle<np.pi:raise ValueError('Expected a convex positive corner sector.')
            divisions=int(np.ceil(angle/np.deg2rad(9.)))
            theta=np.arctan2(a[1],a[0])+np.linspace(0.,angle,divisions+1)
            directions=np.column_stack((np.cos(theta),np.sin(theta)))
            delta=b-a
            distance=determinant/(directions[:,0]*delta[1]-directions[:,1]*delta[0])
            if np.min(distance)<=.2:raise ValueError('The fan core crosses its parent support.')
            # Common inner radii put finer cells at the reentrant vertex without
            # choosing any radius from an independent monitor coordinate.
            layers=[corner+r*directions for r in np.geomspace(.0125,.2,2*levels+1)]
            ends=corner+directions*distance[:,None]
            ends[[0,-1]]=corner+np.stack((a,b))
            inner=layers[-1]
            layers.extend(inner+w*(ends-inner) for w in (.08,.22,.48,1.))
            for j in range(divisions):
                pieces=[[corner,layers[0][j],layers[0][j+1]]]
                pieces.extend([lo[j],hi[j],hi[j+1],lo[j+1]] for lo,hi in zip(layers,layers[1:]))
                for ring,piece in enumerate(pieces):
                    result.append(dict(id=f"{spec['id']}/fan:{edge}:{j}:{ring}",vertices=np.asarray(piece).tolist()))
    return result


def run(case, levels, out, batch=False, fixed_boundary=False,core_radius=0.,training=None,bulk_levels=1,boundary_h=.5,fan=False,linear_corner=False,degree_training=None,split_trained=False):
    out.mkdir(parents=True, exist_ok=False)
    def save(name, data):
        (out/name).write_text(json.dumps(data, allow_nan=False), encoding='utf-8')
    save('solver_provenance.json',solver_provenance(__file__))
    manifest = json.loads((ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    baseline = HERE / 'B1' / f'Case{case}_corner_witness'
    path = json.loads((baseline/'frames.json').read_text(encoding='utf-8'))
    model = slope_case(manifest, f'Case{case}', boundary_h=1e6, support_h=2. if case == 3 else 4.)
    region = model['regions'][0]
    coarse=region['plastic_support']
    specs=corner_fan(coarse,levels) if fan else corner_partition(coarse,levels,core_radius=core_radius)
    marked_degree=[]
    if split_trained and not degree_training:raise ValueError('Trained subdivision requires a support monitor.')
    if degree_training:
        source=json.loads((degree_training/'report.json').read_text(encoding='utf-8'))
        provenance=json.loads((degree_training/'provenance.json').read_text(encoding='utf-8'))
        base=ROOT/Path(provenance['input_folder'].replace('\\','/'))
        for name,digest in provenance['input_hashes'].items():
            assert hashlib.sha256((base/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==digest
        old=json.loads((base/'input.json').read_text(encoding='utf-8'))['regions'][0]['plastic_support']
        assert old==specs and source['case']==case and source['sample_set']=='complete'
        assert source['replayed_frames']==len(path) and source['training_samples']==4*len(old) and source['independent_samples']==8*len(old)
        assert source['owner_cells']==np.repeat(np.arange(len(old)),12).tolist()
        frames=json.loads((degree_training/'frames.json').read_text(encoding='utf-8'))
        per_cell=np.max([f['relative_errors'] for f in frames],axis=0).reshape(-1,12)
        # Only the four standard Gauss points are used to mark supports.
        marked_degree=[s['id'] for s,errors in zip(old,per_cell[:,:4]) if errors.max()>.01]
    if linear_corner or degree_training:
        mixed=[]
        for s in specs:
            v=np.asarray(s['vertices'])
            marked=s['id'] in marked_degree if degree_training else np.linalg.norm(v-[16.,4.],axis=1).min()<=1e-10
            if not marked:
                mixed.append(s)
                continue
            if split_trained:
                mixed.extend(split_virgin_support(s))
                continue
            for j in range(1,len(v)-1):
                mixed.append(dict(id=f"{s['id']}/p1:{j}",vertices=v[[0,j,j+1]].tolist(),degree=1))
        specs=mixed
    marked=[]
    if training is not None:
        audit=json.loads((training/'report.json').read_text(encoding='utf-8'))
        prov=json.loads((training/'provenance.json').read_text(encoding='utf-8'))
        base=ROOT/Path(prov['input_folder'].replace('\\','/'))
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
    if linear_corner or degree_training:model['nonlinear']['point_workers']=1
    model['nonlinear']['partition_source_fallback']=True
    save('input.json', model)
    save('partition.json', dict(levels=levels,corner_fan=fan,linear_corner=linear_corner,split_trained=split_trained,marked_degree=marked_degree,core_radius=core_radius,bulk_levels=bulk_levels,marked_coarse_cells=marked,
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
    parser.add_argument('--fan',action='store_true')
    parser.add_argument('--linear-corner',action='store_true')
    parser.add_argument('--degree-training',type=Path,help='Promote cells selected by the four standard Gauss indicators in a completed support audit.')
    parser.add_argument('--split-trained',action='store_true',help='Subdivide the identical Gauss-marked cells into four virgin P0 children.')
    parser.add_argument('--training',type=Path)
    parser.add_argument('--bulk-levels',choices=[1,2],type=int,default=1)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.case,args.levels,args.out,args.batch_far_fields,args.fixed_boundary,args.core_radius,args.training,args.bulk_levels,args.boundary_h,args.fan,args.linear_corner,args.degree_training,args.split_trained)
