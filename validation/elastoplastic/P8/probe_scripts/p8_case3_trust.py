import sys,json,time,traceback,hashlib,subprocess
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()))
import numpy as np
from scipy.optimize import least_squares
from threadpoolctl import threadpool_limits
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.constitutive_mc import PlasticState
from elasticbem.elastoplastic import CoupledState
from elasticbem.strength_reduction import StrengthReduction

OUT=Path('validation/elastoplastic/P8/probes/Case3_trust_region')
def main():
 OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();base=Path('validation/elastoplastic/P8/Case3_h05_support2')
 model=json.loads((base/'input.json').read_text(encoding='utf-8'));model['nonlinear']['point_workers']=4
 checkpoint=json.loads((base/'accepted.json').read_text(encoding='utf-8'));frame=checkpoint['frames'][-1];raw=frame['coupled']
 with threadpool_limits(1):
  try:
   solver=StrengthReduction(model,.7);p=solver.problem
   with solver._strength(frame['strength_factor']):parent=p.restore(raw)
   before=parent.fingerprint();print(json.dumps(dict(stage='restored',F=frame['strength_factor'],seconds=time.perf_counter()-start)),flush=True)
   with solver._strength(1.15):
    cache={};trace=[]
    def evaluate(x):
     if 'x' not in cache or not np.array_equal(x,cache['x']):
      r,t,z,J=p.reduced_residual(x,1.,parent,1e-13,True);cache.update(x=x.copy(),r=r,t=t,z=z,J=J);trace.append(float(max(abs(r))))
     return cache
    result=least_squares(lambda x:evaluate(x)['r'],p.plastic_vector(parent.plastic_states),jac=lambda x:evaluate(x)['J'],method='trf',x_scale='jac',ftol=1e-14,xtol=1e-14,gtol=1e-14,max_nfev=400)
    v=evaluate(result.x);norm=float(max(abs(v['r'])));checks=None
    if norm<=p.tolerance:
     candidate=CoupledState(p.signature,v['z'],tuple(t.state for t in v['t']),parent.factors+(1.,));checks=p.certify(candidate)
     physical=max(checks['boundary_residual'],checks['constitutive_stress_residual'],checks['local_state_residual'])<=1e-8 and checks['relative_force_imbalance']<=1e-7
    else:physical=False
    assert parent.fingerprint()==before
    report=dict(status='CERTIFIED_ROOT_CANDIDATE' if physical else 'UNDETERMINED',strength_factor=1.15,residual_max=norm,solver_message=result.message,nfev=result.nfev,njev=result.njev,residual_trace=trace,physical_checks=checks,parent_preserved=True,scope='globalization diagnostic; no collapse, Fs or stability conclusion')
  except Exception:report=dict(status='UNDETERMINED',traceback=traceback.format_exc())
 report.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip());(OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n');print(json.dumps(report),flush=True)
if __name__=='__main__':main()
