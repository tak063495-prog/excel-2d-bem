"""Verify displacement-only Kelvin paths against the committed full kernels."""
import ast,hashlib,json,platform,subprocess,sys,time,traceback
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.material import Material,kernels,gradients

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P5/kelvin_potential_audit'
BASE='a8a6e3516f5ba084adfe74bcb7476d087145caab'

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    source=subprocess.check_output(['git','show',f'{BASE}:source/elastic_bem_unified/elasticbem/material.py'],cwd=REPO,text=True,encoding='utf-8')
    reference=dict(np=np);module=ast.parse(source)
    functions=[node for node in module.body if isinstance(node,ast.FunctionDef) and node.name in ('kernels','gradients')]
    exec(compile(ast.Module(body=functions,type_ignores=[]),'committed_kelvin_reference.py','exec'),reference)
    cases=[]
    with threadpool_limits(1):
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            for nu in [-.5,0.,.3,.49]:
                start=time.perf_counter();name=f'{state}_nu{nu}'
                try:
                    rng=np.random.default_rng(19974);x=rng.normal(size=(3,d));y=rng.normal(size=(43,d))+3.
                    normal=rng.normal(size=(43,d));normal/=np.linalg.norm(normal,axis=1)[:,None]
                    mat=Material(E=24000.,nu=nu,dimension=d,state=state,log_reference=2.3)
                    U,D=reference['kernels'](x,y,mat);du,dt=reference['gradients'](x[0],y,normal,mat)
                    for a,b in zip(kernels(x,y,mat),(U,D)):np.testing.assert_array_equal(a,b)
                    for a,b in zip(gradients(x[0],y,normal,mat),(du,dt)):np.testing.assert_array_equal(a,b)
                    fastU,omitted=kernels(x,y,mat,traction=False)
                    fastdu,omitted_gradient=gradients(x[0],y,normal,mat,traction=False)
                    assert omitted is None and omitted_gradient is None
                    np.testing.assert_array_equal(fastU,U);np.testing.assert_array_equal(fastdu,du)
                    for flag in [True,False]:
                        try:kernels(x[:1],x[:1],mat,traction=flag)
                        except ValueError:pass
                        else:raise AssertionError('Coincident kernel accepted.')
                    row=dict(test=name,status='PASS',bitwise_equal=True)
                except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
                row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    result=dict(phase='P5 unused traction kernel omission',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                reference_sha=BASE,reference_source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()))
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return int(result['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
