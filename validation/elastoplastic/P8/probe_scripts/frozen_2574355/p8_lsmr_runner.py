import sys,json,time,traceback,pickle
from pathlib import Path
FROZEN=Path('D:/Work/excel-2d-bem-p8-coefficients');sys.path.insert(0,str(FROZEN/'source/elastic_bem_unified'))
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse.linalg import LinearOperator
from threadpoolctl import threadpool_limits
from elasticbem.elastoplastic import CoupledState
from elasticbem.constitutive_mc import PlasticState

def main():
 out=Path('validation/elastoplastic/P8/probes/cylinder_LSMR');out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();trace=[];cache={};count=0
 with threadpool_limits(1):
  try:
   with Path('.venv/p8_local_coefficient_cache.pkl').open('rb') as stream:p=pickle.load(stream)
   raw=json.loads(Path('validation/elastoplastic/P8/cylinder_local_refine3_h002_workers4_coef1e-7/accepted.json').read_text(encoding='utf-8'));parent=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']));assert parent.fingerprint()==raw['fingerprint']
   best=[float('inf'),None]
   def packet(x):
    nonlocal count
    if 'x' not in cache or not np.array_equal(x,cache['x']):
     update,tr,D=p._local(.9*p.epsilon_elastic+p.S@x,parent,True);r=x-update;cache.update(x=x.copy(),r=r,tr=tr,D=np.array(D));count+=1;n=float(max(abs(r)))
     if n<best[0]:best[:]=[n,x.copy()]
     if count%10==0:trace.append(dict(evaluations=count,residual_max=n));print(json.dumps(trace[-1]),flush=True)
    return cache
   def jac(x):
    D=packet(x)['D'].copy()
    def mv(v):
     v=np.asarray(v).ravel();return v-np.einsum('mij,mj->mi',D,(p.S@v).reshape(p.m,p.ke)).ravel()
    def rmv(v):
     v=np.asarray(v).ravel();return v-p.S.T@np.einsum('mij,mi->mj',D,v.reshape(p.m,p.kp)).ravel()
    return LinearOperator((p.np,p.np),matvec=mv,rmatvec=rmv,dtype=float)
   x0=p.plastic_vector(parent.plastic_states);J=jac(x0);v=np.random.default_rng(987).normal(size=p.np);v/=np.linalg.norm(v);h=1e-7
   fd=(p.reduced_residual(x0+h*v,.9,parent)[0]-p.reduced_residual(x0-h*v,.9,parent)[0])/(2*h);tangent_error=float(np.linalg.norm(fd-J@v)/np.linalg.norm(fd))
   result=least_squares(lambda x:packet(x)['r'],x0,jac=jac,method='trf',tr_solver='lsmr',x_scale=1e-3,ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=150,tr_options=dict(regularize=True,atol=1e-11,btol=1e-11,maxiter=300))
   r,tr,z=p.reduced_residual(result.x,.9,parent);norm=float(max(abs(r)));np.save('.venv/p8_LSMR_iterate.npy',result.x);checks=None;physical=False
   if norm<=p.tolerance:
    candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),parent.factors+(.9,));checks=p.certify(candidate);physical=max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])<=1e-8 and checks['relative_force_imbalance']<=1e-7
    if physical:(out/'candidate.json').write_text(json.dumps(candidate.to_dict(),indent=2),encoding='utf-8',newline='\n')
   report=dict(status='CERTIFIED_ROOT_CANDIDATE' if physical else 'UNDETERMINED',solver_message=str(result.message),residual_max=norm,optimality=float(result.optimality),evaluations=count,analytic_tangent_directional_relative_error=tangent_error,physical_checks=checks,trace=trace)
  except Exception:report=dict(status='UNDETERMINED',traceback=traceback.format_exc(),trace=trace,evaluations=count)
 report['seconds']=time.perf_counter()-start;(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='trace'}),flush=True)
if __name__=='__main__':main()
