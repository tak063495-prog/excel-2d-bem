import sys,json,time,traceback
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import strip_footing_model,polygon_boundary
from elasticbem.adaptive_boundary import align_boundary
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.benchmark_problem import BenchmarkProblem
from run_benchmark import strip_reaction
out=Path('validation/elastoplastic/P8/probes/strip_aligned_h01');out.mkdir(parents=True,exist_ok=True)
model=strip_footing_model(boundary_h=1000.,boundary_grading=1.,support_h=2.)
model=support_aligned_boundary(model,.1,3.);changed=True
model['nonlinear']['max_unknowns']=10000
(out/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
with threadpool_limits(1):
 start=time.perf_counter();steps=[];state=None
 try:
  p=BenchmarkProblem(model);state=p.initial_state();print(json.dumps(dict(stage='assembled',DOF=p.n,aligned=changed,seconds=time.perf_counter()-start)),flush=True)
  for f in [.1,.25,.5,.75,1.]:
   before=state.fingerprint();trial=p.trial(f,state);assert state.fingerprint()==before;state=p.commit(state,trial);steps.append(dict(**trial.report,**strip_reaction(p,state)));print(json.dumps(steps[-1]),flush=True)
  row=dict(status='EQUILIBRIUM_BRANCH_ONLY',steps=steps,accepted=state.to_dict())
 except Exception as exc:row=dict(status='UNDETERMINED',error_code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc(),steps=steps,accepted=None if state is None else state.to_dict())
 row.update(seconds=time.perf_counter()-start)
 (out/'report.json').write_text(json.dumps(row,indent=2),encoding='utf-8',newline='\n')
