import sys,json,time,traceback,hashlib,subprocess,os,argparse
from pathlib import Path
REPO=Path(__file__).resolve().parents[4]
FROZEN=Path(os.environ.get('P8_SOURCE_ROOT',str(REPO))).resolve()
sys.path.insert(0,str(FROZEN/'source/elastic_bem_unified'))
import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import cylinder_model,cylinder_reference
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.plastic_support import SupportCell
from elasticbem.adaptive_geometry import refine_cell
from elasticbem.adaptive_boundary import align_boundary
from elasticbem.benchmark_history import plastic_work_increment
from run_benchmark import cylinder_fields

OUT=None
def write(name,value): (OUT/name).write_text(json.dumps(value,indent=2),encoding='utf-8',newline='\n')
def relative(a,b,floor):return float(np.linalg.norm(np.asarray(a)-b)/max(np.linalg.norm(b),floor))
def main():
 global OUT
 parser=argparse.ArgumentParser(description='Radial trisection from virgin history; physical gates unchanged; no all-P8 PASS.')
 parser.add_argument('--levels',type=int,choices=[1,2],default=1);parser.add_argument('--out',type=Path,required=True)
 parser.add_argument('--graded-angular',type=int,help='Use this angular resolution with graded rings instead of trisection.')
 parser.add_argument('--graded-rings',type=int,default=20)
 parser.add_argument('--inner-band-rings',type=int)
 parser.add_argument('--max-unknowns',type=int,default=10000,help='Explicit dense size ceiling; the solver memory guard remains in force.')
 parser.add_argument('--partition-source-fallback',action='store_true')
 parser.add_argument('--radial-exponent',type=float,default=1.65)
 parser.add_argument('--batch-far-fields',action='store_true')
 parser.add_argument('--boundary-h',type=float,default=.02,help='Maximum target boundary element length in metres.')
 args=parser.parse_args();OUT=args.out
 OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();steps=[];state=None
 model=(cylinder_model(args.graded_angular,args.graded_rings,boundary_h=args.boundary_h,boundary_grading=3.,radial_grading=args.radial_exponent,inner_band_rings=args.inner_band_rings)
        if args.graded_angular is not None else cylinder_model(16,16,boundary_h=args.boundary_h,boundary_grading=3.))
 fine=[];retained=[]
 for i,old in enumerate(model['regions'][0]['plastic_support']):
  if args.graded_angular is not None or i>=64:fine.append(old);retained.append(old['id']);continue
  cell=SupportCell(old['vertices'],'cylinder');children=[cell]
  for _ in range(args.levels):children=[new for parent in children for new in refine_cell(parent,0)]
  central=min(range(len(children)),key=lambda j:np.linalg.norm(children[j].center-cell.center))
  for j,child in enumerate(children):
   item=dict(vertices=child.vertices.tolist(),id=old['id'] if j==central else old['id']+f'/radial{3**args.levels}:{j}')
   if j==central:item['history_point']=cell.center.tolist();retained.append(old['id'])
   fine.append(item)
 model['regions'][0]['plastic_support']=fine;model['nonlinear'].update(max_unknowns=args.max_unknowns,point_workers=4,source_coefficient_stress_atol=1e-7)
 if args.batch_far_fields:model['nonlinear']['batch_far_fields']=True
 if args.partition_source_fallback:model['nonlinear']['partition_source_fallback']=True
 model,aligned=align_boundary(model)
 write('input.json',model)
 refinement=(dict(angular=args.graded_angular,radial=args.graded_rings,radial_grading=args.radial_exponent,inner_band_rings=args.inner_band_rings) if args.graded_angular is not None else
             dict(original_cells=256,retained_points=len(retained),selected_cells=64,radial_levels=args.levels))
 write('refinement.json',dict(**refinement,boundary_h=args.boundary_h,boundary_aligned=aligned,refined_cells=len(fine),history='Full load replay from virgin state.'))
 write('provenance.json',dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=FROZEN,text=True).strip(),source_hashes={str(p.relative_to(FROZEN)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (FROZEN/'source/elastic_bem_unified/elasticbem').glob('*.py')},point_workers=4,blas_threads_per_worker=1,driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()))
 with threadpool_limits(1):
  try:
   p=benchmark_problem(model);state=p.initial_state();frames=[state];work_history=[];work=0.;cells=[cell for _,cell,_ in p.bindings];print(json.dumps(dict(stage='assembled',seconds=time.perf_counter()-start,DOF=p.n,cells=p.m)),flush=True)
   for f in [.5,.75,.9,1.]:
    parent=state;trial=p.trial(f,parent);state=p.commit(parent,trial);increment=plastic_work_increment(cells,parent.plastic_states,state.plastic_states);work+=increment;work_history.append(dict(load_factor=f,increment=increment,cumulative=work));steps.append(trial.report);frames.append(state);write('accepted.json',state.to_dict());write('frames.json',dict(version=1,frames=[s.to_dict() for s in frames]));write('work_history.json',dict(definition='Accepted sigma_new:delta_epsilon_p times fixed support measure',steps=work_history));print(json.dumps(dict(stage='accepted',**trial.report)),flush=True)
   detail=cylinder_fields(p,state);coarse=json.loads((REPO/'validation/elastoplastic/P8/cylinder_a16_r16_h002_workers4/report.json').read_text(encoding='utf-8'))['detail']
   write('fields.json',detail)
   spatial=dict(displacement=relative(coarse['displacement'],np.array(detail['displacement']),1e-12),stress=relative(coarse['stress'],np.array(detail['stress']),1.))
   trial=p.trial(1.,frames[1]);large=p.commit(frames[1],trial)
   write('large_increment_accepted.json',large.to_dict())
   increment=dict(boundary=relative(large.boundary_unknown,state.boundary_unknown,1e-12),stress=relative([s.stress for s in large.plastic_states],np.array([s.stress for s in state.plastic_states]),1.),plastic_strain=relative([s.plastic_strain for s in large.plastic_states],np.array([s.plastic_strain for s in state.plastic_states]),1e-12),equivalent_plastic_strain=relative([s.equivalent_plastic_strain for s in large.plastic_states],np.array([s.equivalent_plastic_strain for s in state.plastic_states]),1e-12),large_increment_physical_checks=trial.report)
   endpoint_work=float(sum(cell.measure*np.sum(s.stress*s.plastic_strain) for s,(_,cell,_) in zip(state.plastic_states,p.bindings)))
   large_work=work_history[0]['cumulative']+plastic_work_increment(cells,frames[1].plastic_states,large.plastic_states)
   increment['plastic_dissipation']=abs(large_work-work)/max(abs(work),1e-15)
   ref=cylinder_reference([1.07],10.);rp=ref['plastic_radius']
   def density(r):
    q=cylinder_reference([r],10.);ep=q['radial_displacement'][0]/r-(q['hoop_stress'][0]-.3*(q['radial_stress'][0]+q['axial_stress'][0]))/30000.
    return np.pi*10.*ep*r
   expected_work,quad_error=quad(density,1.,rp,epsabs=1e-13,epsrel=1e-11)
   active=[i for i,s in enumerate(state.plastic_states) if s.equivalent_plastic_strain>1e-14];support_front=max(np.linalg.norm(v) for i in active for v in p.bindings[i][1].vertices)
   mechanism=dict(work_definition='Cumulative accepted sigma_new:delta_epsilon_p',endpoint_stress_plastic_strain_work=endpoint_work,active_cells=len(active),outer_active_support_radius=support_front,reference_plastic_radius=rp,radius_relative_error=abs(support_front-rp)/rp,plastic_work=work,reference_plastic_work=expected_work,work_relative_error=abs(work-expected_work)/expected_work,reference_quadrature_error=quad_error)
   row=dict(status='COMPLETED_EQUILIBRIA_ONLY',detail=detail,spatial_difference_from_radial16=spatial,increment_comparison=increment,mechanism=mechanism)
  except Exception as exc:row=dict(status='UNDETERMINED',error_code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc())
 row.update(benchmark_schema=2,seconds=time.perf_counter()-start,steps=steps,phase_gate='UNMET; cylinder metrics alone do not certify all P8 benchmarks');write('report.json',row);print(json.dumps({k:v for k,v in row.items() if k not in ['steps','detail']}),flush=True)
 return int(row['status']=='UNDETERMINED')
if __name__=='__main__':raise SystemExit(main())
