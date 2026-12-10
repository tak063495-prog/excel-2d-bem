import sys,json,time,pickle,traceback
from pathlib import Path
FROZEN=Path('D:/Work/excel-2d-bem-p8-coefficients');sys.path.insert(0,str(FROZEN/'source/elastic_bem_unified'))
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from threadpoolctl import threadpool_limits
from elasticbem.elastoplastic import CoupledState
from elasticbem.constitutive_mc import PlasticState
from elasticbem.benchmarks import cylinder_reference

def main():
 out=Path('validation/elastoplastic/P8/probes/cylinder_reference_seed');out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();history=[]
 with threadpool_limits(1):
  try:
   with Path('.venv/p8_local_coefficient_cache.pkl').open('rb') as stream:p=pickle.load(stream)
   raw=json.loads(Path('validation/elastoplastic/P8/cylinder_local_refine3_h002_workers4_coef1e-7/accepted.json').read_text(encoding='utf-8'));parent=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']));coords=p._cell_points(range(p.m));r=np.linalg.norm(coords,axis=1);er=coords/r[:,None];et=np.c_[-er[:,1],er[:,0]];ref=cylinder_reference(r,9.);ep=ref['radial_displacement']/r-(ref['hoop_stress']-.3*(ref['radial_stress']+ref['axial_stress']))/30000.;P=2*(30000/2.6)*ep[:,None,None]*(et[:,:,None]*et[:,None,:]-er[:,:,None]*er[:,None,:]);x=np.c_[P[:,0,0],P[:,1,1],np.zeros(p.m),P[:,0,1]].ravel()/30000.
   for iteration in range(41):
    update,tr,D=p._local(.9*p.epsilon_elastic+p.S@x,parent,True);rvec=x-update;norm=float(max(abs(rvec)));history.append(norm);print(json.dumps(dict(iteration=iteration,residual_max=norm)),flush=True)
    if norm<=p.tolerance:break
    if iteration==40:raise RuntimeError('REFERENCE_SEED_NEWTON_LIMIT')
    J=np.eye(p.np)
    for i,d in enumerate(D):J[i*p.kp:(i+1)*p.kp]-=d@p.S[i*p.ke:(i+1)*p.ke]
    delta=lu_solve(lu_factor(J),-rvec)
    for cut in range(32):
     v=x+delta*2.**(-cut);rr,_,_=p.reduced_residual(v,.9,parent)
     if np.linalg.norm(rr)<(1-1e-4*2.**(-cut))*np.linalg.norm(rvec):x=v;break
    else:raise RuntimeError('REFERENCE_SEED_LINE_SEARCH')
   rvec,tr,z=p.reduced_residual(x,.9,parent);candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),parent.factors+(.9,));checks=p.certify(candidate);physical=max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])<=1e-8 and checks['relative_force_imbalance']<=1e-7
   result=dict(status='CERTIFIED_ROOT_CANDIDATE' if physical else 'UNDETERMINED',checks=checks,history=history,scope='Independent reference used only as an explicitly diagnostic initial guess; no input/tolerance/history changes')
   if physical:(out/'candidate.json').write_text(json.dumps(candidate.to_dict(),indent=2),encoding='utf-8',newline='\n')
  except Exception:result=dict(status='UNDETERMINED',traceback=traceback.format_exc(),history=history)
 result['seconds']=time.perf_counter()-start;(out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in result.items() if k!='history'}),flush=True)
if __name__=='__main__':main()
