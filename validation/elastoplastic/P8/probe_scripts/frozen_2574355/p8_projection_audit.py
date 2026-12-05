import sys,json,time,pickle
from pathlib import Path
FROZEN=Path('D:/Work/excel-2d-bem-p8-coefficients');sys.path.insert(0,str(FROZEN/'source/elastic_bem_unified'))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.elastoplastic import CoupledState
from elasticbem.constitutive_mc import PlasticState

def main():
 out=Path('validation/elastoplastic/P8/probes/cylinder_source_projection_audit');out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();rows=[]
 with threadpool_limits(1):
  with Path('.venv/p8_local_coefficient_cache.pkl').open('rb') as stream:p=pickle.load(stream)
  raw=json.loads(Path('validation/elastoplastic/P8/cylinder_local_refine3_h002_workers4_coef1e-7/accepted.json').read_text(encoding='utf-8'));parent=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']));x=p.plastic_vector(parent.plastic_states)
  for load in [.8,.9]:
   update,tr,D=p._local(load*p.epsilon_elastic+p.S@x,parent,True);D=np.array(D);r=x-update;v=np.random.default_rng(345).normal(size=p.np);v/=np.linalg.norm(v);h=1e-7
   jv=v-np.einsum('mij,mj->mi',D,(p.S@v).reshape(p.m,p.ke)).ravel();fd=(p.reduced_residual(x+h*v,load,parent)[0]-p.reduced_residual(x-h*v,load,parent)[0])/(2*h)
   active=[i for i,t in enumerate(tr) if t.report['branch']!='elastic'];cols=(np.array(active)[:,None]*p.kp+np.arange(p.kp)).ravel();J=np.eye(len(cols))
   for row,i in enumerate(active):J[row*p.kp:(row+1)*p.kp]-=D[i]@p.R[i*p.ke:(i+1)*p.ke,cols]
   eig=np.linalg.eigvals(J);result=dict(load=load,residual_max=float(max(abs(r))),active_points=len(active),tangent_FD_relative_error=float(np.linalg.norm(jv-fd)/np.linalg.norm(fd)),active_jacobian_min_real_eigenvalue=float(min(eig.real)) if len(eig) else None,negative_real_eigenvalues=int(sum(eig.real<-1e-7)),maximum_imaginary_eigenvalue=float(max(abs(eig.imag))) if len(eig) else 0.,scope='Source-only infinite-domain R projection diagnostic with same local material branches; not a physical load or collapse model')
   rows.append(result);print(json.dumps(result),flush=True)
 report=dict(status='DIAGNOSTIC_ONLY',tests=rows,seconds=time.perf_counter()-start);(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n')
if __name__=='__main__':main()
