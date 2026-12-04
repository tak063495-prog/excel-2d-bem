"""P5 public fixed-action API must reject extra/nonfinite unknowns and fields."""
import hashlib,json,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.model import BoundaryActions
from generate_examples import block_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P5/boundary_input_audit'

def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    with threadpool_limits(1):
        actions=BoundaryActions.from_model(block_model(2,n=2));n=actions.n
        u,t=actions.decode(np.zeros(n));bad=[v.copy() for v in u];bad[0][0,0]=np.nan
        checks=[('decode extra unknown',lambda:actions.decode(np.zeros(n+1))),
                ('decode missing unknown',lambda:actions.decode(np.zeros(n-1))),
                ('decode nonfinite',lambda:actions.decode(np.full(n,np.nan))),
                ('pre extra unknown',lambda:actions.pre(np.zeros(n+1))),
                ('pre nonfinite',lambda:actions.pre(np.full(n,np.nan))),
                ('apply missing region',lambda:actions.apply([],t)),
                ('apply nonfinite',lambda:actions.apply(bad,t)),
                ('apply shape',lambda:actions.apply([np.zeros((1,2))],t))]
        for name,fn in checks:
            start=time.perf_counter()
            try:
                try:fn()
                except ValueError:pass
                else:raise AssertionError('Malformed public action input accepted.')
                row=dict(test=name,status='PASS')
            except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
        vector=np.arange(n)/n
        np.testing.assert_array_equal(actions.operator()@np.column_stack([vector,2*vector]),np.column_stack([actions.matvec(vector),actions.matvec(2*vector)]))
    result=dict(phase='P5 public boundary input regression',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
