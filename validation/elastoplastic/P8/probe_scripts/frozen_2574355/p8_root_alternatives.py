import sys,json,time,traceback,pickle,argparse
from pathlib import Path
FROZEN=Path('D:/Work/excel-2d-bem-p8-coefficients');sys.path.insert(0,str(FROZEN/'source/elastic_bem_unified'))
import numpy as np
from scipy.optimize import root
from threadpoolctl import threadpool_limits
from elasticbem.elastoplastic import CoupledState
from elasticbem.constitutive_mc import PlasticState

def main():
 a=argparse.ArgumentParser();a.add_argument('method',choices=['anderson','krylov']);args=a.parse_args();out=Path('validation/elastoplastic/P8/probes/cylinder_'+args.method);out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();evaluations=0;trace=[]
 with threadpool_limits(1):
  try:
   with Path('.venv/p8_local_coefficient_cache.pkl').open('rb') as stream:p=pickle.load(stream)
   raw=json.loads(Path('validation/elastoplastic/P8/cylinder_local_refine3_h002_workers4_coef1e-7/accepted.json').read_text(encoding='utf-8'));parent=CoupledState(raw['signature'],raw['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in raw['plastic_states']),tuple(raw['factors']));assert parent.fingerprint()==raw['fingerprint'] and parent.signature==p.signature;before=parent.fingerprint()
   def fun(x):
    nonlocal evaluations
    evaluations+=1;r=p.reduced_residual(x,.9,parent)[0];n=float(max(abs(r)))
    if evaluations%20==0:trace.append(dict(evaluations=evaluations,residual_max=n));print(json.dumps(trace[-1]),flush=True)
    if n>10.:raise RuntimeError('Diagnostic residual diverged; no state accepted.')
    return -r if args.method=='anderson' else r
   options=dict(maxiter=400 if args.method=='anderson' else 100,fatol=1e-12,line_search='armijo',jac_options=dict(M=12,alpha=.5,w0=.01) if args.method=='anderson' else dict(rdiff=1e-8,inner_maxiter=30))
   result=root(fun,p.plastic_vector(parent.plastic_states),method=args.method,options=options);r,tr,z=p.reduced_residual(result.x,.9,parent);norm=float(max(abs(r)));physical=False;checks=None
   if norm<=p.tolerance:
    candidate=CoupledState(p.signature,z,tuple(t.state for t in tr),parent.factors+(.9,));checks=p.certify(candidate)
    physical=max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])<=1e-8 and checks['relative_force_imbalance']<=1e-7
    if physical:(out/'candidate.json').write_text(json.dumps(candidate.to_dict(),indent=2),encoding='utf-8',newline='\n')
   assert parent.fingerprint()==before;report=dict(status='CERTIFIED_ROOT_CANDIDATE' if physical else 'UNDETERMINED',method=args.method,residual_max=norm,solver_success=bool(result.success),solver_message=str(result.message),evaluations=evaluations,physical_checks=checks,parent_preserved=True,trace=trace)
  except Exception:report=dict(status='UNDETERMINED',method=args.method,traceback=traceback.format_exc(),evaluations=evaluations,trace=trace)
 report['seconds']=time.perf_counter()-start;(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in report.items() if k!='trace'}),flush=True)
if __name__=='__main__':main()
