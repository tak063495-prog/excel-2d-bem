import sys,json,time,copy,traceback,os,hashlib,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1]
sys.path.insert(0,str(ROOT))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import polygon_boundary,slope_case
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.material import Material
from elasticbem.elastoplastic import NonlinearError
out=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'srm_history';out.mkdir(parents=True,exist_ok=True)
poly=[[0,0],[1,0],[1,1],[0,1]]
bcs=[dict(type=['u','u'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.]),dict(type=['t','t'],values=[0.,0.]),dict(type=['u','t'],values=[0.,0.])]
v,e,b=polygon_boundary(poly,bcs,.25)
model=dict(dimension=2,state='plane_strain',gravity_direction=[0.,-1.],regions=[dict(name='constrained_column',vertices=v,elements=e,element_order=2,boundary_conditions=b,material=dict(E=30000.,nu=.3,gamma=20.,model='mohr_coulomb',c=2.,phi_deg=0.,psi_deg=0.),plastic_support=[dict(vertices=poly,id='column')])],nonlinear=dict(method='reduced_lu'))
(out/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8',newline='\n')
with threadpool_limits(1):
 try:
  solver=StrengthReduction(model,.5);state=solver.initial_state();rows=[];material=Material(E=30000.,nu=.3,dimension=3)
  for kind,f in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.),('strength',2.)]:
   before=state.fingerprint();trial=solver.trial_gravity(f,state) if kind=='gravity' else solver.trial_strength(f,state);assert state.fingerprint()==before
   state=solver.commit(state,trial);F=state.current.strength_factor;load=state.current.coupled.factor;c=2./F;v=-10.*load;H=material.nu/(1-material.nu)*v
   if H-v>2*c:H=v+2*c
   strain=(v-2*material.nu*H)/material.E
   plastic=0.
   if H-v>=2*c-1e-12:
    strain=(v+4*c/3)/(material.lam+2*material.mu/3);plastic=strain-(v-2*material.nu*H)/material.E
   expected=np.diag([H,v,H]);expected_ep=np.diag([-plastic/2,plastic,-plastic/2]);s=state.current.coupled.plastic_states[0]
   stress_error=float(np.linalg.norm(s.stress-expected)/max(np.linalg.norm(expected),1));ep_error=float(np.linalg.norm(s.plastic_strain-expected_ep))
   assert stress_error<1e-8,(stress_error,s.stress,expected)
   assert ep_error<1e-10,(ep_error,s.plastic_strain,expected_ep)
   restored=solver.restore(json.loads(json.dumps(state.to_dict())));assert restored.fingerprint()==state.fingerprint()
   rows.append(dict(kind=kind,F=F,gravity=load,stress_error=stress_error,plastic_strain_error=ep_error,checks=trial.report))
  # Reject stale acceptance, load/strength reversal, corrupt checkpoint, family changes.
  guards=[]
  for name,fn in [('stale',lambda:solver.commit(solver.initial_state(),trial)),('gravity_after_strength',lambda:solver.trial_gravity(1.,state)),('reverse_strength',lambda:solver.trial_strength(1.,state))]:
   try:fn()
   except ValueError:guards.append(name)
   else:raise AssertionError(name)
  bad=copy.deepcopy(state.to_dict());bad['frames'][-1]['strength_factor']=3.
  try:solver.restore(bad)
  except ValueError:guards.append('checkpoint_corruption')
  else:raise AssertionError('checkpoint_corruption')
  old=solver.problem.bindings
  try:
   with solver._strength(1.):raise RuntimeError('injected')
  except RuntimeError:pass
  assert solver.problem.bindings is old;guards.append('exception_context_restored')
  old_trial=solver.problem.trial
  def fail(*args):raise NonlinearError('INJECTED_FAILURE','Injected equilibrium failure.')
  solver.problem.trial=fail
  failed,failure=solver.advance('strength',3.,state)
  solver.problem.trial=old_trial
  assert failed is state and failure['classification']=='UNDETERMINED; not collapse' and solver.problem.bindings is old
  guards.append('failed_equilibrium_rollback_no_Fs')
  phi_model=copy.deepcopy(model);phi_model['regions'][0]['material']['phi_deg']=25.
  phi_solver=StrengthReduction(phi_model,.7)
  with phi_solver._strength(1.8) as q:
   par=q.bindings[0][2]
   assert abs(par.c-2./1.8)<1e-15 and abs(np.tan(np.deg2rad(par.phi_deg))-np.tan(np.deg2rad(25.))/1.8)<1e-15 and par.psi_deg==0
  guards.append('c_and_tangent_phi_reduction')
  fresh=StrengthReduction(model,.5);assert fresh.restore(state.to_dict()).fingerprint()==state.fingerprint();guards.append('fresh_solver_restart')
  result=dict(status='PASS',steps=rows,guards=guards,final=state.to_dict(),scope='collocated fixed-cell oracle and history only; no Fs or spatial convergence claim')
 except Exception:result=dict(status='FAIL',traceback=traceback.format_exc())
 (out/'result.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in result.items() if k!='final'}),flush=True)

provenance=dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
(out/'provenance.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8',newline='\n')
raise SystemExit(result['status']!='PASS')
