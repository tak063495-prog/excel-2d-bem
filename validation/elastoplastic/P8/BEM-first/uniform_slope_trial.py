"""Virgin replay after uniform P0 subdivision, with original material/history."""
import argparse
import copy
import time
from relocate_case3 import HERE,ROOT,read,write,solver_provenance
from elasticbem.benchmarks import split_virgin_support
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction


def run(case,levels):
    base=HERE/f'refinement/Case{case}-corrected-L5';model=copy.deepcopy(read(base/'input.json'));reference=read(base/'accepted.json')['frames']
    out=HERE/f'refinement/Case{case}-uniform-L{levels}';out.mkdir(parents=True,exist_ok=False)
    for region in model['regions']:
        supports=region['plastic_support']
        for _ in range(levels):supports=[child for spec in supports for child in split_virgin_support(spec)]
        region['plastic_support']=supports
    manifest=read(ROOT/'docs/elastoplastic_bem/srm_cases_1_4.json')
    partition=validate_polygon_partition(manifest['vertices'],[SupportCell(s['vertices']) for s in model['regions'][0]['plastic_support']])
    model=support_aligned_boundary(model,.5,3.)
    model['nonlinear'].update(batch_far_fields=True,partition_source_fallback=True)
    write(out/'input.json',model);write(out/'partition.json',dict(uniform_levels=levels,virgin_replay=True,**partition))
    write(out/'provenance.json',solver_provenance(__file__));start=time.perf_counter()
    solver=StrengthReduction(model,reference[0]['strength_factor']);state=solver.initial_state();rows=[];failure=None
    for frame in reference[1:]:
        F=frame['strength_factor'];g=frame['coupled']['factors'][-1];before=state.fingerprint()
        try:
            trial=solver.trial_gravity(g,state) if g>state.current.coupled.factor else solver.trial_strength(F,state)
            state=solver.commit(state,trial);rows.append(trial.report)
            write(out/'accepted.json',state.to_dict());write(out/'physical.json',rows)
            print(case,levels,g,F,'ACCEPTED',flush=True)
        except Exception as exc:
            assert state.fingerprint()==before
            failure=dict(gravity=g,F=F,code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True);break
    write(out/'report.json',dict(status='ACCEPTED_REFERENCE_PATH' if failure is None else 'UNDETERMINED',failure=failure,
        supports=len(model['regions'][0]['plastic_support']),accepted=len(rows),Fs=None,seconds=time.perf_counter()-start,
        scope='Uniform source subdivision and support-aligned boundary replay; independent points, branch limit and Fs convergence remain separate.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--case',type=int,choices=[1,2,3,4],default=3);parser.add_argument('--levels',type=int,choices=[1,2],default=1);args=parser.parse_args()
    with threadpool_limits(1):run(args.case,args.levels)
