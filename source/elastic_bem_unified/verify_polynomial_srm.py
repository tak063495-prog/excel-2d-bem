"""Polynomial SRM monitor dispatch, complete replay and rollback on failure."""
import hashlib,json,os,time,traceback
from pathlib import Path
from unittest.mock import patch
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import polygon_boundary
from elasticbem.benchmark_boundary import support_aligned_boundary
from elasticbem.polynomial_state import triangular_state_model
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_monitor import audit_srm_path
from elasticbem.adaptive_support import AdaptiveConfig
from elasticbem.elastoplastic import NonlinearError

REPO=Path(__file__).resolve().parents[2]
OUT=Path(os.environ.get('P8_POLY_SRM_OUTPUT',str(REPO/'validation/elastoplastic/P8/BEM-first/B2/srm_monitor')))


def column(degree):
    poly=[[0,0],[1,0],[1,1],[0,1]]
    bc=[dict(type=['u','u'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.]),dict(type=['t','t'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.])]
    v,e,b=polygon_boundary(poly,bc,10.)
    model=dict(dimension=2,state='plane_strain',gravity_direction=[0.,-1.],regions=[dict(name='column',vertices=v,elements=e,element_order=2,boundary_conditions=b,
        material=dict(E=30000.,nu=.3,gamma=20.,model='mohr_coulomb',c=100.,phi_deg=0.,psi_deg=0.),plastic_support=[dict(vertices=poly,id='column')])],nonlinear=dict(method='reduced_lu',point_workers=1))
    return triangular_state_model(support_aligned_boundary(model,.25,1.),degree)


def main():
    OUT.mkdir(parents=True,exist_ok=True);rows=[]
    with threadpool_limits(1):
        for degree in [1,2]:
            start=time.perf_counter()
            try:
                model=column(degree);solver=StrengthReduction(model,.5);state=solver.initial_state()
                for kind,f in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.),('strength',2.)]:
                    state,report=solver.advance(kind,f,state);assert report['converged'],report
                before=state.fingerprint();bindings=solver.problem.bindings
                report=audit_srm_path(solver,state,AdaptiveConfig(audit_samples=4))
                assert report['converged'] and report['complete_history_audited'] and len(report['replayed_frames'])==5
                assert len(report['cell_indicators'])==2 and report['indicator_owner']=='physical_polynomial_patch'
                assert report['maximum_constitutive_path_residual']<1e-8
                with patch('elasticbem.polynomial_monitor.fields',side_effect=NonlinearError('INJECTED_QUADRATURE_UNMET','Regression injection.')):
                    try:audit_srm_path(solver,state)
                    except NonlinearError as exc:assert exc.code=='INJECTED_QUADRATURE_UNMET'
                    else:raise AssertionError('Failed field evaluation swallowed.')
                assert state.fingerprint()==before and solver.problem.bindings is bindings
                (OUT/f'p{degree}_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n')
                row=dict(status='PASS',degree=degree,maximum_monitor_error=max(report['cell_indicators']),replayed_frames=5,quadrature_failure_rollback=True)
            except Exception:row=dict(status='FAIL',degree=degree,traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-start;rows.append(row);print(json.dumps(row),flush=True)
    result=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,
        source_hashes={f:hashlib.sha256((REPO/'source/elastic_bem_unified/elasticbem'/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in ['polynomial_state.py','polynomial_problem.py','polynomial_monitor.py','srm_monitor.py','parallel_benchmark.py']})
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
