"""P4 static-review regression: late quadrature failure retains accepted state."""
import hashlib,json,platform,subprocess,sys,time,traceback
from pathlib import Path
from datetime import datetime,timezone
from unittest.mock import patch
import numpy as np
import psutil
from threadpoolctl import threadpool_limits
from elasticbem.elastoplastic import DenseElastoplasticProblem
from verify_elastoplastic import affine_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P4/fault_audit'

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    try:
        with threadpool_limits(1):
            problem=DenseElastoplasticProblem(affine_model(2,'plane_strain')[0])
            old=problem.initial_state();accepted=problem.commit(old,problem.trial(.25,old))
            before=accepted.fingerprint();expected_u,expected_t=problem.boundary_fields(accepted)
            with patch('elasticbem.elastoplastic.source_displacement',side_effect=RuntimeError('injected source quadrature exhaustion')):
                regions,u,t,report=problem.solve_path([.5],accepted)
            assert not report['converged'] and report['error_code']=='PHYSICAL_QUADRATURE_UNMET',report
            assert report['accepted_factors']==[.25] and report['last_accepted_factor']==.25
            assert report['failure']['accepted_history_preserved']
            assert accepted.fingerprint()==before==regions[0]['coupled_history'].fingerprint()
            for a,b in zip(u+t,expected_u+expected_t):np.testing.assert_array_equal(a,b)
        row=dict(status='PASS',detail=report['failure'])
    except Exception:row=dict(status='FAIL',traceback=traceback.format_exc())
    result=dict(phase='P4 late quadrature fault regression',**row,seconds=time.perf_counter()-start,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(row),flush=True)
    return int(row['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
