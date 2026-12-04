"""Run unchanged previous regressions without overwriting their committed evidence."""
import hashlib,json,os,subprocess,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];SOURCE=REPO/'source/elastic_bem_unified'
OUT=HERE/'compatibility';OUT.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
snapshot={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (SOURCE/'elasticbem').glob('*.py')}
rows=[]
for script in ['verify.py','verify_fmm3d.py','verify_curved3d.py','verify_baseline_edges.py']:
    start=time.perf_counter()
    with (OUT/(script+'.log')).open('w',encoding='utf-8') as log:
        run=subprocess.run([sys.executable,str(SOURCE/script)],cwd=SOURCE,env=env,stdout=log,stderr=subprocess.STDOUT)
    row=dict(test=script,status='PASS' if run.returncode==0 else 'FAIL',seconds=time.perf_counter()-start);rows.append(row);print(json.dumps(row),flush=True)
for module,method,options in [('verify_elastic_elimination','main',['--quick']),('verify_adaptive_history','run',[]),('verify_constitutive_mc','main',[])]:
    start=time.perf_counter();folder=OUT/module;folder.mkdir(exist_ok=True)
    code=f'import sys;from pathlib import Path;import {module} as m;m.OUT=Path(sys.argv[1]);sys.argv=["verify"]+{options!r};raise SystemExit(m.{method}())'
    with (OUT/(module+'.log')).open('w',encoding='utf-8') as log:
        run=subprocess.run([sys.executable,'-c',code,str(folder)],cwd=SOURCE,env=env,stdout=log,stderr=subprocess.STDOUT)
    row=dict(test=module,status='PASS' if run.returncode==0 else 'FAIL',seconds=time.perf_counter()-start);rows.append(row);print(json.dumps(row),flush=True)
result=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,source_sha256_lf=snapshot)
(OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
raise SystemExit(result['status']!='PASS')
