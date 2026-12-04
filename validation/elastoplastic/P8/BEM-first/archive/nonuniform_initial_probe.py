import sys,time,json,traceback,numpy as np
from pathlib import Path
sys.path.insert(0,'source/elastic_bem_unified')
from verify_elastoplastic import affine_model
from elasticbem.meshes import Mesh
from elasticbem.polynomial_state import triangular_state_model
from elasticbem.parallel_benchmark import benchmark_problem
from threadpoolctl import threadpool_limits
out=Path('validation/elastoplastic/P8/BEM-first/B2/nonuniform_manufactured');out.mkdir(parents=True,exist_ok=True);rows=[]
with threadpool_limits(1):
 for degree in [0,1,2]:
  model,_=affine_model(2,'plane_strain');model=triangular_state_model(model,degree);spec=model['regions'][0];mesh=Mesh(spec['vertices'],spec['elements'],2,2);mu=30000/2.6;A=10/(2*mu)+.001;b=.001;x,y=mesh.x.T;u=np.c_[A*x+.5*b*(x*x+y*y),-A*y-b*x*y];spec['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=u[3*e:3*(e+1)].tolist()) for e in range(mesh.ne)];model['nonlinear']=dict(method='reduced_lu',max_unknowns=2000,point_workers=1);start=time.perf_counter()
  try:
   p=benchmark_problem(model);parent=p.initial_state();trial=p.trial(1.,parent);s=p.commit(parent,trial);expected=np.diag([10.,-10.,0.]);err=max(np.linalg.norm(t.stress-expected)/np.linalg.norm(expected) for t in s.plastic_states);ep=max(np.linalg.norm(t.plastic_strain-np.diag([.001+.001*cell.center[0],-.001-.001*cell.center[0],0.])) for t,(_,cell,_) in zip(s.plastic_states,p.bindings));row=dict(degree=degree,status='CERTIFIED_ROOT',stress_error=float(err),plastic_strain_maximum_error=float(ep),checks=trial.report)
  except Exception as exc:row=dict(degree=degree,status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc())
  row['seconds']=time.perf_counter()-start;rows.append(row);print(json.dumps(row),flush=True)
(out/'report.json').write_text(json.dumps(dict(cases=rows,scope='Exact compatible quadratic boundary displacement and linear plastic eigenstress; constant yield stress. Same triangular topology and boundary for p0/p1/p2; not Fs.'),indent=2),encoding='utf-8',newline='\n')
