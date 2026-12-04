import sys,json,traceback,time,hashlib
from pathlib import Path
sys.path.insert(0,'source/elastic_bem_unified')
from threadpoolctl import threadpool_limits
from verify_adaptive_matrices import boundary_case
rows=[]
with threadpool_limits(1):
 for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
  for gamma in [0.,20.]:
   start=time.perf_counter()
   try:r=dict(status='PASS',detail=boundary_case(d,state,gamma))
   except Exception:r=dict(status='FAIL',traceback=traceback.format_exc())
   r.update(dimension=d,state=state,gamma=gamma,seconds=time.perf_counter()-start);rows.append(r);print(json.dumps(r),flush=True)
root=Path('validation/interior_map_roundoff/existing');root.mkdir(parents=True,exist_ok=True)
report=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',cases=rows,source_LF_sha256=hashlib.sha256(Path('source/elastic_bem_unified/elasticbem/interior_maps.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest());(root/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n')
