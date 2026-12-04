"""P5 gravity must participate in the same reduced load/history equations."""
import hashlib,json,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
import psutil
from threadpoolctl import threadpool_limits
import verify_elastic_elimination as regression
from verify_gravity import column_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P5/coupled_gravity'

def main():
    (OUT/'inputs').mkdir(parents=True,exist_ok=True);regression.OUT=OUT;cases=[]
    with threadpool_limits(1):
        for state,c in [('plane_strain',2.),('plane_stress',1e6)]:
            start=time.perf_counter();model=column_model(2,state);spec=model['regions'][0]
            spec['material'].update(model='mohr_coulomb',c=c,phi_deg=0.,psi_deg=0.)
            spec['plastic_support']=[dict(vertices=[[0,0],[1,0],[1,1],[0,1]])]
            model['load_steps']=[.25,.5,.75,1.]
            try:
                detail=regression.comparison(model,state)
                row=dict(test=state,status='PASS',cohesion_kPa=c,detail=detail)
            except Exception:row=dict(test=state,status='FAIL',traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    result=dict(phase='P5 reduced gravity coupling',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
