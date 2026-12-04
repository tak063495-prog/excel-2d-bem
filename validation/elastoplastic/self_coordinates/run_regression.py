"""Unchanged gate thresholds, redirected evidence for the self-coordinate repair."""
import hashlib,json,os,subprocess,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];SOURCE=REPO/'source/elastic_bem_unified'
group=sys.argv[1];OUT=HERE/group;OUT.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
snapshot={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (SOURCE/'elasticbem').glob('*.py')}
jobs={'baseline':[(name,None,[]) for name in ['verify.py','verify_fmm3d.py','verify_curved3d.py','verify_baseline_edges.py']]+[('verify_gravity','main',[])],
      'source':[('verify_source_fmm','main',[])],
      'coupling2d':[('verify_fmm_coupling','main',[])],
      'coupling3d':[('verify_fmm_coupling','main',['--3d'])]}
rows=[]
for module,method,options in jobs[group]:
    start=time.perf_counter();folder=OUT/module;folder.mkdir(exist_ok=True)
    if method:
        code=f'import sys;from pathlib import Path;import {module} as m;m.OUT=Path(sys.argv[1]);sys.argv=["verify"]+{options!r};raise SystemExit(m.{method}())'
        command=[sys.executable,'-c',code,str(folder)]
    else:command=[sys.executable,str(SOURCE/module)]
    with (OUT/(module+'.log')).open('w',encoding='utf-8') as log:
        run=subprocess.run(command,cwd=SOURCE,env=env,stdout=log,stderr=subprocess.STDOUT)
    row=dict(test=module,status='PASS' if run.returncode==0 else 'FAIL',seconds=time.perf_counter()-start);rows.append(row);print(json.dumps(row),flush=True)
result=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,source_sha256_lf=snapshot)
(OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
raise SystemExit(result['status']!='PASS')
