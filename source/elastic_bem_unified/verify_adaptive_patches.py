"""P6 3D plastic subdivision and a manufactured nonconvex elastic limit."""
import json,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Mesh
from elasticbem.adaptive_support import AdaptiveSolver
from verify_elastoplastic import affine_model
from verify_constitutive_mc import oracle

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P6/patches'


def plastic3d():
    model,epsilon=affine_model(3,'three_dimensional');model['adaptive_support']=dict(enabled=True,max_cells=4,audit_samples=4,response_samples=8)
    solver=AdaptiveSolver(model);parent=solver.initial_state();before=parent.fingerprint();trial=solver.trial(.25,parent)
    assert parent.fingerprint()==before
    expected=oracle(trial.problem.bindings[0][2].elastic.stress(.25*epsilon),trial.problem.bindings[0][2])
    error=np.linalg.norm(trial.candidate.current.plastic_states[0].stress-expected)/max(np.linalg.norm(expected),1.)
    assert error<1e-6,error
    assert trial.report['spatial_iterations'][0]['refined_cells']==3
    assert max(trial.report['spatial_iterations'][0]['response_difference'].values())<.01
    assert trial.report['monitor']['maximum_independent_yield_indicator']<.01
    return dict(relative_stress_error=error,report=trial.report)


def nonconvex():
    polygon=np.array([[0,0],[20,0],[20,4],[16,4],[10,10],[0,10]],float);vertices=polygon.tolist();elements=[]
    for i in range(len(polygon)):
        vertices.append(((polygon[i]+polygon[(i+1)%len(polygon)])/2).tolist());elements.append([i,len(vertices)-1,(i+1)%len(polygon)])
    mesh=Mesh(vertices,elements,2,2);epsilon=np.array([[1e-5,2e-5],[2e-5,-1e-5]])
    spec=dict(name='concave',vertices=vertices,elements=elements,material=dict(E=14000.,nu=.3,model='mohr_coulomb',c=1e6,phi_deg=0.,psi_deg=0.),
              boundary_conditions=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*(e+1)]@epsilon.T).tolist()) for e in range(mesh.ne)])
    model=dict(dimension=2,state='plane_strain',regions=[spec],adaptive_support=dict(enabled=True,audit_samples=4,response_samples=8))
    solver=AdaptiveSolver(model);trial=solver.trial(1.,solver.initial_state());assert trial.problem.m==4
    points=np.array([[3.,2.],[10.,2.],[15.,2.],[5.,7.]])
    u,s,_=solver._fields(trial.problem,trial.candidate.current,{0:points})[0];expected=trial.problem.regions[0]['mat'].stress(epsilon)
    ue=float(np.linalg.norm(u-points@epsilon.T)/np.linalg.norm(points@epsilon.T));se=float(np.max(np.linalg.norm(s-expected,axis=(1,2)))/max(np.linalg.norm(expected),1.))
    assert max(ue,se)<1e-6,(ue,se)
    assert not trial.problem.sources(trial.candidate.current,0)
    return dict(area=sum(c.measure for k,c,p in trial.problem.bindings),automatic_triangles=trial.problem.m,relative_u_error=ue,relative_stress_error=se,report=trial.report)


def run():
    OUT.mkdir(parents=True,exist_ok=True);cases=[]
    for name,fn in [('nonconvex manufactured elastic limit',nonconvex),('3D uniform plastic trisection',plastic3d)]:
        start=time.perf_counter()
        try:row=dict(test=name,status='PASS',detail=fn())
        except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
        row['seconds']=time.perf_counter()-start;cases.append(row);print(json.dumps(row),flush=True)
    report=dict(status='PASS' if all(c['status']=='PASS' for c in cases) else 'FAIL',cases=cases)
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');return int(report['status']!='PASS')


if __name__=='__main__':
    with threadpool_limits(1):raise SystemExit(run())
