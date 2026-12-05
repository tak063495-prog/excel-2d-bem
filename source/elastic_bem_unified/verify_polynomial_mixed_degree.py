"""Mixed P0 quadrilateral and P2 triangular supports with a constant oracle."""
import json,hashlib,os,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from verify_elastoplastic import affine_model
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.constitutive_mc import integrate
from elasticbem.polynomial_state import triangular_state_model


def main():
    default=Path(__file__).resolve().parents[2]/'validation/elastoplastic/P8/BEM-first/B2/mixed_degree'
    out=Path(os.environ.get('P8_POLY_MIXED_OUTPUT',default));out.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:
            model,epsilon=affine_model(2,'plane_strain');spec=model['regions'][0]
            spec['plastic_support']=[dict(vertices=[[0,0],[.5,0],[.5,1],[0,1]],degree=0),dict(vertices=[[.5,0],[1,0],[1,1]],degree=2),dict(vertices=[[.5,0],[1,1],[.5,1]],degree=2)]
            model['nonlinear']=dict(method='reduced_lu',point_workers=1,max_unknowns=2000);p=benchmark_problem(model);parent=p.initial_state();before=parent.fingerprint();trial=p.trial(.5,parent);state=p.commit(parent,trial)
            oracle=integrate(.5*epsilon,p.bindings[0][2],parent.plastic_states[0],p.state).state
            error=max(np.linalg.norm(s.stress-oracle.stress)/np.linalg.norm(oracle.stress) for s in state.plastic_states);assert error<1e-7 and p.m==13 and len(p.polynomial_groups)==3
            bad,_=affine_model(2,'plane_strain');bad['regions'][0]['plastic_support'][0]['degree']=2
            try:benchmark_problem(bad)
            except ValueError as exc:assert 'triangular' in str(exc)
            else:raise AssertionError('Native quadrilateral P2 incorrectly accepted.')
            for degree in [True,np.bool_(False),1.,3]:
                try:triangular_state_model(model,degree)
                except ValueError:pass
                else:raise AssertionError('Invalid polynomial degree accepted.')
            assert parent.fingerprint()==before
            result=dict(status='PASS',stress_relative_error=float(error),approximation=p.approximation_report(),physical_checks=trial.report,native_quad_p2_rejected=True,invalid_degrees_rejected=True)
        except Exception:result=dict(status='FAIL',traceback=traceback.format_exc())
    result['seconds']=time.perf_counter()-start;result['source_hashes']={f:hashlib.sha256((Path(__file__).parent/'elasticbem'/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in ['polynomial_problem.py','polynomial_state.py']}
    (out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(result),flush=True);return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
