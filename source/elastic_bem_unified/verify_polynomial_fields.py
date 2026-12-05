"""Nonuniform exact plastic BEM solution and independent off-node replay."""
import hashlib,json,os,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from verify_elastoplastic import affine_model
from elasticbem.meshes import Mesh
from elasticbem.polynomial_state import triangular_state_model
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.polynomial_monitor import audit_polynomial_path

REPO=Path(__file__).resolve().parents[2]
default_output=(Path(os.environ['P8_OUTPUT'])/'nonuniform_fields' if 'P8_OUTPUT' in os.environ
                else REPO/'validation/elastoplastic/P8/BEM-first/B2/nonuniform_fields')
OUT=Path(os.environ.get('P8_POLY_FIELDS_OUTPUT',default_output))


def manufactured(degree,angle=0.):
    model,_=affine_model(2,'plane_strain');model=triangular_state_model(model,degree)
    spec=model['regions'][0];mesh=Mesh(spec['vertices'],spec['elements'],2,2)
    mu=spec['material']['E']/(2*(1+spec['material']['nu']));A=10/(2*mu)+.001;b=.001
    x,y=mesh.x.T;u=np.c_[A*x+.5*b*(x*x+y*y),-A*y-b*x*y]
    Q=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    spec['vertices']=(np.array(spec['vertices'])@Q.T).tolist()
    for support in spec['plastic_support']:support['vertices']=(np.array(support['vertices'])@Q.T).tolist()
    u=u@Q.T
    spec['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=u[3*e:3*(e+1)].tolist()) for e in range(mesh.ne)]
    model['nonlinear']=dict(method='reduced_lu',max_unknowns=2000,point_workers=1)
    return model,Q


def main():
    OUT.mkdir(parents=True,exist_ok=True);rows=[]
    with threadpool_limits(1):
        for degree,angle in [(0,0.),(1,0.),(2,0.),(1,.47),(2,.47)]:
            start=time.perf_counter();label=f'p{degree}_angle{angle}';folder=OUT/label;folder.mkdir(exist_ok=True)
            model,Q=manufactured(degree,angle);(folder/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
            try:
                p=benchmark_problem(model);parent=p.initial_state();before=parent.fingerprint()
                try:trial=p.trial(1.,parent)
                except Exception as exc:
                    if degree or getattr(exc,'code',None)!='PHYSICAL_RESIDUAL_UNMET':raise
                    assert parent.fingerprint()==before
                    row=dict(status='EXPECTED_P0_SPATIAL_LIMITATION',code=exc.code,checks=exc.report)
                else:
                    state=p.commit(parent,trial);rotation=np.eye(3);rotation[:2,:2]=Q
                    expected=rotation@np.diag([10.,-10.,0.])@rotation.T
                    stress_error=max(np.linalg.norm(t.stress-expected)/np.linalg.norm(expected) for t in state.plastic_states)
                    ep_error=max(np.linalg.norm(t.plastic_strain-rotation@np.diag([.001+.001*(cell.center@Q)[0],-.001-.001*(cell.center@Q)[0],0.])@rotation.T) for t,(_,cell,_) in zip(state.plastic_states,p.bindings))
                    assert stress_error<1e-7 and ep_error<1e-9
                    audit=audit_polynomial_path(p,[parent,state]);assert audit['converged'] and audit['complete_history_audited']
                    assert audit['maximum_constitutive_path_residual']<1e-6
                    (folder/'accepted.json').write_text(json.dumps(state.to_dict(),indent=2),encoding='utf-8',newline='\n')
                    (folder/'spatial_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8',newline='\n')
                    try:audit_polynomial_path(p,[state])
                    except ValueError:pass
                    else:raise AssertionError('Incomplete monitor replay accepted.')
                    row=dict(status='PASS',stress_error=float(stress_error),plastic_strain_error=float(ep_error),checks=trial.report,independent_monitor={k:v for k,v in audit.items() if k!='last_fields'})
                assert parent.fingerprint()==before
            except Exception:row=dict(status='FAIL',traceback=traceback.format_exc())
            row.update(degree=degree,rotation_radians=angle,seconds=time.perf_counter()-start);rows.append(row);print(json.dumps(row),flush=True)
    files=['polynomial_state.py','polynomial_problem.py','polynomial_monitor.py','srm_monitor.py','parallel_benchmark.py']
    result=dict(status='PASS' if all(r['status']!='FAIL' for r in rows) else 'FAIL',cases=rows,
        source_hashes={f:hashlib.sha256((REPO/'source/elastic_bem_unified/elasticbem'/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in files},
        scope='Same two triangular supports and quadratic boundary for P0/P1/P2. Exact uniform yield stress, compatible linear plastic strain; finite off-node audit, not a slope/Fs or P8 phase pass.')
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n')
    return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
