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
 out=Path('validation/elastoplastic/P8/probes/cylinder_fischer_burmeister');out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();trace=[];cache={};count=0
 with threadpool_limits(1):
  try:
   with Path('.venv/p8_local_coefficient_cache.pkl').open('rb') as stream:p=pickle.load(stream)
   raw=json.loads(Path('validation/elastoplastic/P8/cylinder_local_refine3_h002_workers4_coef1e-7/accepted.json').read_text(encoding='utf-8'));parent=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']));m=p.m;alpha=1/2.6;W=np.empty((p.ne,2*m));W[:,0::2]=p.S[:,0::4]-p.S[:,1::4];W[:,1::2]=p.S[:,3::4];M=np.empty((2*m,2*m));M[0::2]=alpha*(W[0::3]-W[1::3]);M[1::2]=2*alpha*W[2::3];M-=np.eye(2*m);elastic=(.9*alpha*np.c_[p.epsilon_elastic[0::3]-p.epsilon_elastic[1::3],2*p.epsilon_elastic[2::3]]).ravel();old=p.plastic_vector(parent.plastic_states).reshape(m,4)[:,[0,3]].copy();c=10/30000.
   def packet(x):
    nonlocal count
    if 'x' not in cache or not np.array_equal(x,cache['x']):
     q=x[:2*m].reshape(m,2);g=x[2*m:];s=(elastic+M@x[:2*m]).reshape(m,2);rho=np.linalg.norm(s,axis=1);safe=np.maximum(rho,1e-15);n=s/safe[:,None];y=c-rho;t=np.maximum(np.hypot(g,y),1e-15);pg=g/t-1;py=y/t-1;r=np.r_[(q-old-g[:,None]*n).ravel(),t-g-y];cache.update(x=x.copy(),r=r,g=g.copy(),n=n,rho=safe,pg=pg,py=py);count+=1
     if count%10==0:trace.append(dict(evaluations=count,residual_max=float(max(abs(r)))));print(json.dumps(trace[-1]),flush=True)
    return cache
   def jac(x):
    v=packet(x);g=v['g'];n=v['n'];rho=v['rho'];pg=v['pg'];py=v['py']
    def mv(d):
     d=np.asarray(d).ravel();ds=(M@d[:2*m]).reshape(m,2);dot=np.einsum('mi,mi->m',n,ds);dn=(ds-n*dot[:,None])/rho[:,None];flow=d[:2*m].reshape(m,2)-g[:,None]*dn-d[2*m:,None]*n;fb=pg*d[2*m:]-py*dot;return np.r_[flow.ravel(),fb]
    def rmv(d):
     d=np.asarray(d).ravel();flow=d[:2*m].reshape(m,2);fb=d[2*m:];dot=np.einsum('mi,mi->m',n,flow);adj=-g[:,None]*(flow-n*dot[:,None])/rho[:,None]-py[:,None]*fb[:,None]*n;return np.r_[d[:2*m]+M.T@adj.ravel(),-dot+pg*fb]
    return LinearOperator((3*m,3*m),matvec=mv,rmatvec=rmv,dtype=float)
   x0=np.zeros(3*m);v=np.random.default_rng(621).normal(size=3*m);v/=np.linalg.norm(v);h=1e-8;J=jac(x0);fd=(packet(x0+h*v)['r'].copy()-packet(x0-h*v)['r'].copy())/(2*h);fd_error=float(np.linalg.norm(fd-J@v)/np.linalg.norm(fd))
   result=least_squares(lambda x:packet(x)['r'],x0,jac=jac,method='trf',tr_solver='lsmr',x_scale=1e-3,ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=200,tr_options=dict(regularize=True,atol=1e-11,btol=1e-11,maxiter=300));x=result.x;full=np.zeros((m,4));full[:,0]=x[:2*m:2];full[:,1]=-full[:,0];full[:,3]=x[1:2*m:2];r,tr,z=p.reduced_residual(full.ravel(),.9,parent);norm=float(max(abs(r)));checks=None;physical=False
   np.save('.venv/p8_FB_iterate.npy',full.ravel())
   if norm<=p.tolerance:
    candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),parent.factors+(.9,));checks=p.certify(candidate);physical=max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])<=1e-8 and checks['relative_force_imbalance']<=1e-7
    if physical:(out/'candidate.json').write_text(json.dumps(candidate.to_dict(),indent=2),encoding='utf-8',newline='\n')
   report=dict(status='CERTIFIED_ROOT_CANDIDATE' if physical else 'UNDETERMINED',fischer_residual_max=float(max(abs(packet(x)['r']))),full_MC_residual_max=norm,solver_message=str(result.message),jacobian_FD_relative_error=fd_error,physical_checks=checks,evaluations=count,trace=trace,scope='Specialized planar Tresca diagnostic with zz intermediate assumption; original full MC residual and physical gates remain mandatory')
  except Exception:report=dict(status='UNDETERMINED',traceback=traceback.format_exc(),trace=trace,evaluations=count)
 report['seconds']=time.perf_counter()-start;(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='trace'}),flush=True)
if __name__=='__main__':main()
