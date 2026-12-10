import sys,json,time,traceback
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()))
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_monitor import audit_srm_path
from elasticbem.adaptive_support import AdaptiveConfig
base=Path('validation/elastoplastic/P8/probes/slope_aligned');out=Path('validation/elastoplastic/P8/probes/Case3_strength_aligned')
model=json.loads((base/'input.json').read_text());checkpoint=json.loads((out/'report.json').read_text())['accepted'];start=time.perf_counter()
with threadpool_limits(1):
 try:
  solver=StrengthReduction(model,.7);state=solver.restore(checkpoint)
  report=audit_srm_path(solver,state,AdaptiveConfig(audit_samples=4),lambda q:print(json.dumps(q),flush=True),stop_on_violation=True)
  report['seconds']=time.perf_counter()-start;(out/'spatial_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k not in ['last_fields','cell_indicators']}),flush=True)
 except Exception:
  (out/'spatial_audit_failure.txt').write_text(traceback.format_exc(),encoding='utf-8');print(traceback.format_exc(),flush=True)
