import sys,json,time,traceback,subprocess
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.elastoplastic import CoupledState,NonlinearError
from elasticbem.constitutive_mc import commit_trial

OUT=Path('validation/elastoplastic/P8/probes/Case3_displacement_branch')
def main():
 OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();base=Path('validation/elastoplastic/P8/Case3_h05_support2');steps=[]
 model=json.loads((base/'input.json').read_text(encoding='utf-8'));model['nonlinear']['point_workers']=4
 checkpoint=json.loads((base/'accepted.json').read_text(encoding='utf-8'));frame=checkpoint['frames'][-1];raw=frame['coupled']
 with threadpool_limits(1):
  try:
   solver=StrengthReduction(model,.7);p=solver.problem;F=frame['strength_factor']
   with solver._strength(F):parent=p.restore(raw)
   control=min([(p.length*parent.boundary_unknown[c+1],c+1,k,i) for kind,nodes,c,scale in p.groups if kind=='external' for k,i in nodes if not p.regions[k]['mask'][i,1]])
   _,index,k,i=control;initial_control=p.length*parent.boundary_unknown[index]
   print(json.dumps(dict(stage='restored',F=F,control_index=index,point=p.regions[k]['mesh'].x[i].tolist(),displacement=initial_control,seconds=time.perf_counter()-start)),flush=True)
   for number in range(8):
    before=parent.fingerprint();target=p.length*parent.boundary_unknown[index]*1.10
    w=np.r_[p.plastic_vector(parent.plastic_states),F+.001];history=[]
    def evaluate(w,jac=False):
     strength=float(w[-1]);q=w[:-1]
     if not np.isfinite(strength) or strength<=0:raise ValueError('Strength factor must stay positive.')
     with solver._strength(strength):packet=p.reduced_residual(q,1.,parent,1e-13,jac)
     r,tr,z=packet[:3];res=np.r_[r,z[index]-target/p.length]
     if not jac:return res,tr,z
     h=1e-5*max(1.,strength)
     with solver._strength(strength+h):plus=p.reduced_residual(q,1.,parent)[0]
     with solver._strength(strength-h):minus=p.reduced_residual(q,1.,parent)[0]
     J=np.empty((p.np+1,p.np+1));J[:-1,:-1]=packet[3];J[:-1,-1]=(plus-minus)/(2*h);J[-1,:-1]=p.Zp[index];J[-1,-1]=0.
     return res,tr,z,J
    for iteration in range(61):
     r,tr,z,J=evaluate(w,True);norm=float(max(abs(r)));history.append(norm)
     if norm<=p.tolerance:break
     if iteration==60:raise NonlinearError('BRANCH_NONLINEAR_LIMIT','Displacement branch unresolved.',dict(residual_history=history))
     delta=np.linalg.solve(J,-r)
     for cut in range(24):
      candidate=w+delta*2.**(-cut)
      try:rr,_,_=evaluate(candidate)
      except (ValueError,RuntimeError):continue
      if np.linalg.norm(rr)<(1-1e-4*2.**(-cut))*np.linalg.norm(r):w=candidate;break
     else:raise NonlinearError('BRANCH_LINE_SEARCH_UNRESOLVED','Displacement branch unresolved.',dict(residual_history=history))
    nextF=float(w[-1]);candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),parent.factors+(1.,))
    with solver._strength(nextF):checks=p.certify(candidate)
    if max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])>1e-8 or checks['relative_force_imbalance']>1e-7:
     raise NonlinearError('BRANCH_PHYSICAL_RESIDUAL_UNMET','Independent displacement branch checks fail.',checks)
    for old,trial in zip(parent.plastic_states,tr):commit_trial(old,trial)
    assert parent.fingerprint()==before
    row=dict(step=number,F=nextF,previous_F=F,control_displacement=p.length*z[index],requested_displacement=target,iterations=iteration,residual_history=history,physical_checks=checks,classification='CERTIFIED_ROOT_ONLY; stability and Fs not established')
    steps.append(row);F=nextF;parent=candidate
    (OUT/'accepted_branch.json').write_text(json.dumps(dict(strength_factor=F,coupled=parent.to_dict()),indent=2),encoding='utf-8',newline='\n');print(json.dumps(row),flush=True)
   report=dict(status='COMPLETED_ROOT_BRANCH_ONLY',steps=steps)
  except Exception as exc:report=dict(status='UNDETERMINED',error_code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc(),steps=steps)
 report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),phase_gate='PENDING; not Fs or collapse')
 (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='steps'}),flush=True)
if __name__=='__main__':main()
