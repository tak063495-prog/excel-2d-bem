import copy,json,sys,time,traceback,os,hashlib,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
sys.path.insert(0,str(ROOT))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem import Mesh
from elasticbem.adaptive_problem import AdaptiveProblem
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.benchmarks import slope_case,cylinder_model
from verify_elastoplastic import affine_model,mixed_model
OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'assembly';OUT.mkdir(parents=True,exist_ok=True)
manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
models=[]
for state in ('plane_strain','plane_stress'):
 model,_=affine_model(2,state);r=model['regions'][0];r['vertices']=(np.array(r['vertices'])*1.7).tolist()
 for bc in r['boundary_conditions']:bc['values']=(np.array(bc['values'])*1.7).tolist()
 r['plastic_support'][0]['vertices']=(np.array(r['plastic_support'][0]['vertices'])*1.7).tolist()
 models.append((state+'_scale1.7',model,True));models.append((state+'_mixed',mixed_model(state),True))
model=slope_case(manifest,'Case1',boundary_h=4.,support_h=6.);r=model['regions'][0];r['material']['gamma']=0.;mesh=Mesh(r['vertices'],r['elements'],2,2);eps=np.array([[-.002,.006],[.006,-.002]])
r['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*(e+1)]@eps.T).tolist()) for e in range(mesh.ne)]
models.append(('nonconvex_affine',model,True));models.append(('cylinder_maps',cylinder_model(4,2,boundary_h=.5),False))
with threadpool_limits(1):
 for name,model,history in models:
  start=time.perf_counter();(OUT/(name+'_input.json')).write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
  try:
   a=AdaptiveProblem(model);b=BenchmarkProblem(model);differences={};bytes_equal={}
   for key in ('A','L','Q','R','b','known_strain','S'):
    left=getattr(a,key);right=getattr(b,key);np.testing.assert_array_equal(left,right)
    differences[key]=float(np.max(abs(left-right))) if left.size else 0.;bytes_equal[key]=left.tobytes()==right.tobytes()
   errors=[]
   if history:
    aa=a.initial_state();bb=b.initial_state()
    for f in ([.25,.5] if name=='nonconvex_affine' else model['load_steps']):
     ta=a.trial(f,aa);aa=a.commit(aa,ta);tb=b.trial(f,bb);bb=b.commit(bb,tb)
     error=max(float(np.linalg.norm(aa.boundary_unknown-bb.boundary_unknown)/max(np.linalg.norm(aa.boundary_unknown),1e-12)),
               max(float(np.linalg.norm(x.plastic_strain-y.plastic_strain)/max(np.linalg.norm(x.plastic_strain),1e-12)) for x,y in zip(aa.plastic_states,bb.plastic_states)))
     assert error<1e-6,error;errors.append(error)
   row=dict(status='PASS',test=name,maximum_map_differences=differences,raw_bytes_equal=bytes_equal,history_errors=errors)
  except Exception:row=dict(status='FAIL',test=name,traceback=traceback.format_exc())
  row['seconds']=time.perf_counter()-start;(OUT/(name+'_result.json')).write_text(json.dumps(row,indent=2),encoding='utf-8',newline='\n');print(json.dumps(row),flush=True)

provenance=dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
(OUT/'provenance.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8',newline='\n')
raise SystemExit(any(json.loads(p.read_text(encoding='utf-8'))['status']!='PASS' for p in OUT.glob('*_result.json')))
