import sys,json,time,traceback,argparse,hashlib
from pathlib import Path
sys.path.insert(0,str(Path('source/elastic_bem_unified').resolve()));sys.path.insert(0,'validation/elastoplastic/P8/reference')
from threadpoolctl import threadpool_limits
from slope_fem import SlopeFEM,TurningCandidate

def main():
 a=argparse.ArgumentParser();a.add_argument('--h',type=float,default=2.);args=a.parse_args();out=Path(f'validation/elastoplastic/P8/probes/Case3_independent_FEM_branch_h{args.h}');out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();manifest=json.loads(Path('docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'));mat=dict(manifest['material'],c=20.,phi_deg=5.);rows=[];path=[];candidate=None
 with threadpool_limits(1):
  try:
   p=SlopeFEM(mat,args.h);state=p.initial();control=p.control_row([4.61182336182336,10.])
   for F,load in [(.7,.1),(.7,.25),(.7,.5),(.7,.75),(.7,1.),(.8,1.),(.9,1.),(1.,1.),(1.1,1.)]:
    state,report=p.trial(F,load,state);report['control_displacement']=float(control@state.u);rows.append(report);path.append(dict(F=F,gravity=load,u=state.u.tolist()));print(json.dumps(report),flush=True)
   for i in range(12):
    target=-.08295863853983108*1.1**i
    state,report=p.displacement_trial(state,control,target);rows.append(report);path.append(dict(F=report['F'],gravity=1.,u=state.u.tolist()));print(json.dumps(report),flush=True)
    if report['maximum_displacement']>.5:break
   result=dict(status='COMPLETED_ROOT_BRANCH_ONLY',steps=rows)
  except TurningCandidate as exc:
   candidate=exc.report;result=dict(status='CERTIFIED_TURNING_CANDIDATE',steps=rows,turning_candidate=candidate,classification='Not committed; Fs convergence and mechanism not established')
  except Exception:result=dict(status='UNDETERMINED',traceback=traceback.format_exc(),steps=rows,classification='not collapse; not Fs bracket')
 result.update(seconds=time.perf_counter()-start,reference_code_hash=hashlib.sha256(Path('validation/elastoplastic/P8/reference/slope_fem.py').read_bytes()).hexdigest(),material=mat,grid_h=args.h,scope='Independent P2 triangular global discretization; exact MC point law shared; no Fs certification')
 (out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');(out/'displacement_path.json').write_text(json.dumps(path,indent=2),encoding='utf-8',newline='\n')
 print(json.dumps({k:v for k,v in result.items() if k!='steps'}),flush=True)
if __name__=='__main__':main()
