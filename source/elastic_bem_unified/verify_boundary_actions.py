"""Compare extracted fixed actions bitwise with the actual pre-P5 source."""
import ast,copy,hashlib,json,platform,subprocess,sys,time,traceback
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import psutil
from threadpoolctl import threadpool_limits
from elasticbem.model import BoundaryActions
from generate_examples import block_model,two_material_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
OUT=REPO/'validation/elastoplastic/P5/boundary_action_audit'
BASE='a8a6e3516f5ba084adfe74bcb7476d087145caab'

def legacy_setup():
    source=subprocess.check_output(['git','show',f'{BASE}:source/elastic_bem_unified/elasticbem/model.py'],cwd=REPO,text=True,encoding='utf-8')
    module=ast.parse(source);solve=next(n for n in module.body if isinstance(n,ast.FunctionDef) and n.name=='solve_model')
    begin=next(i for i,n in enumerate(solve.body) if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='start')
    end=next(i for i,n in enumerate(solve.body) if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='config')
    setup=copy.deepcopy(solve);setup.name='_legacy_setup'
    setup.body=copy.deepcopy(solve.body[begin:end])+[ast.Return(value=ast.Call(func=ast.Name(id='locals',ctx=ast.Load()),args=[],keywords=[]))]
    environment=dict(__name__='elasticbem.pre_p5_reference',__package__='elasticbem')
    exec(compile(module,'pre_P5_model.py','exec'),environment)
    exec(compile(ast.fix_missing_locations(ast.Module(body=[setup],type_ignores=[])),'pre_P5_setup.py','exec'),environment)
    return environment['_legacy_setup'],hashlib.sha256(source.encode()).hexdigest()

def main():
    OUT.mkdir(parents=True,exist_ok=True);cases=[];legacy,source_hash=legacy_setup()
    with threadpool_limits(1):
        for d,state in [(2,'plane_strain'),(2,'plane_stress'),(3,'three_dimensional')]:
            for order in [0,2]:
                for fn in [block_model,two_material_model]:
                    name=f'{fn.__name__}_{state}_order{order}';start=time.perf_counter()
                    try:
                        model=fn(d,state,n=2 if d==2 else 1,order=order);old=legacy(model)
                        actions=BoundaryActions(old['regions'],old['pairs'],old['paired'])
                        for a,b in zip(actions.u0+actions.t0,old['u0']+old['t0']):np.testing.assert_array_equal(a,b)
                        rng=np.random.default_rng(19842)
                        for _ in range(8):
                            z=rng.normal(size=old['n']);v=rng.normal(size=old['n'])
                            u,t=actions.decode(z);ou,ot=old['decode'](z)
                            for a,b in zip(u+t,ou+ot):np.testing.assert_array_equal(a,b)
                            np.testing.assert_array_equal(actions.matvec(z),old['A']@z)
                            np.testing.assert_array_equal(actions.pre(v),old['pre'](v))
                        cases.append(dict(test=name,status='PASS',random_vectors=8,DOF=old['n'],seconds=time.perf_counter()-start))
                    except Exception:cases.append(dict(test=name,status='FAIL',traceback=traceback.format_exc(),seconds=time.perf_counter()-start))
                    print(json.dumps(cases[-1]),flush=True)
        # The public factory isolates the fixed model from caller mutation.
        model=block_model(2);actions=BoundaryActions.from_model(model);original=actions.regions[0]['mesh'].vertices.copy()
        model['regions'][0]['vertices'][0][0]=900.;model['regions'][0]['material']['E']=1.
        np.testing.assert_array_equal(actions.regions[0]['mesh'].vertices,original)
        assert actions.regions[0]['mat'].E==30000.
    report=dict(phase='P5 fixed boundary action extraction',status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases,
                reference_sha=BASE,reference_model_source_sha256=source_hash,factory_input_isolated=True,
                verified_at=datetime.now(timezone.utc).isoformat(),source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
                source_hashes={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')},
                environment=dict(python=sys.version,platform=platform.platform()),peak_rss_bytes=getattr(psutil.Process().memory_info(),'peak_wset',None))
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    return int(report['status']!='PASS')

if __name__=='__main__':raise SystemExit(main())
