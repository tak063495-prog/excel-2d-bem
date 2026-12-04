import sys,json,time,traceback
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import slope_case,polygon_boundary
from elasticbem.adaptive_boundary import align_boundary
from elasticbem.strength_reduction import StrengthReduction
out=Path('validation/elastoplastic/P8/probes/slope_aligned');out.mkdir(parents=True,exist_ok=True)
manifest=json.loads(Path('docs/elastoplastic_bem/srm_cases_1_4.json').read_text())
model=slope_case(manifest,'Case3',boundary_h=1000.,support_h=4.)
model,changed=align_boundary(model);r=model['regions'][0];polygon=np.array(r['vertices'])[np.array(r['elements'])[:,0]];bcs=[]
for old in r['boundary_conditions']:
 q=dict(type=old['type'],values=old['values']);bcs.append(q)
v,e,b=polygon_boundary(polygon,bcs,1.,3.);r.update(vertices=v,elements=e,boundary_conditions=b)
(out/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
with threadpool_limits(1):
 start=time.perf_counter();steps=[];state=None
 try:
  solver=StrengthReduction(model,.7);state=solver.initial_state();print(json.dumps(dict(stage='assembled',DOF=solver.problem.n,aligned=changed,seconds=time.perf_counter()-start)),flush=True)
  for f in [.1,.25,.5,.75,1.]:
   state,report=solver.advance('gravity',f,state);steps.append(report);print(json.dumps(report),flush=True)
   if not report['converged']:break
  row=dict(status='EQUILIBRIUM_BRANCH_ONLY' if steps[-1]['converged'] else 'UNDETERMINED',steps=steps,accepted=state.to_dict())
 except Exception:row=dict(status='UNDETERMINED',traceback=traceback.format_exc())
 row.update(seconds=time.perf_counter()-start)
 (out/'report.json').write_text(json.dumps(row,indent=2),encoding='utf-8',newline='\n')
