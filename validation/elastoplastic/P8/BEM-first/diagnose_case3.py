"""B1 fixed Case3 h=1 support: direct/full vs reduced residual and tangents."""
import argparse,hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];SOURCE=Path(os.environ.get('P8_SOURCE_ROOT',str(REPO)));sys.path.insert(0,str(SOURCE/'source/elastic_bem_unified'))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.elastoplastic import DenseElastoplasticProblem


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--input-directory',type=Path,required=True);parser.add_argument('--load',type=float,required=True);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
    out=args.out;out.mkdir(parents=True,exist_ok=True);base=args.input_directory;model=json.loads((base/'input.json').read_text(encoding='utf-8'));model['nonlinear']['point_workers']=1;data=json.loads((base/'accepted.json').read_text(encoding='utf-8'));F=data['frames'][-1]['strength_factor'];load=args.load;start=time.perf_counter();last=None;first=None;trace=[]
    def write(name,value):(out/name).write_text(json.dumps(value,indent=2),encoding='utf-8',newline='\n')
    write('input.json',model);write('parent.json',data);write('provenance.json',dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=SOURCE,text=True).strip(),driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),F=F,requested_gravity=load,scope='Current fixed-parent P4 physical recertification; algebraic diagnostics do not assert a full new SRM path'))
    with threadpool_limits(1):
        try:
            solver=StrengthReduction(model,.7);p=solver.problem
            with solver._strength(F):
                parent=p.restore(data['frames'][-1]['coupled']);before=parent.fingerprint();original=p.reduced_residual
                def residual(v,factor,old,rtol=1e-13,jacobian=False):
                    nonlocal last,first
                    result=original(v,factor,old,rtol,jacobian)
                    if jacobian:
                        last=(v.copy(),result)
                        if first is None:first=last
                        trace.append(dict(norm=float(max(abs(result[0]))),branches=[t.report['branch'] for t in result[1]]));print(json.dumps(dict(stage='reduced_Newton',iteration=len(trace)-1,residual=trace[-1]['norm'])),flush=True)
                    return result
                p.reduced_residual=residual
                try:t=p.trial(load,parent);reduced=dict(status='CERTIFIED_EQUILIBRIUM',checks=t.report);write('reduced_candidate.json',t.candidate.to_dict())
                except Exception as exc:reduced=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}))
                x,(r,tr,z,J)=first;np.save(out/'linearization_p.npy',x);rng=np.random.default_rng(294);directions=[('random',rng.normal(size=p.np)),('Newton',np.linalg.solve(J,-r))];fd=[]
                for label,v in directions:
                    v=v/np.linalg.norm(v)
                    for h in [1e-6,1e-7,1e-8,1e-9]:
                        rp,tp,_=original(x+h*v,load,parent);rm,tm,_=original(x-h*v,load,parent);target=J@v
                        fd.append(dict(direction=label,h=h,central_relative_error=float(np.linalg.norm((rp-rm)/(2*h)-target)/np.linalg.norm(target)),forward_relative_error=float(np.linalg.norm((rp-r)/h-target)/np.linalg.norm(target)),changed_plus_active_sets=sum(a.active_faces!=b.active_faces for a,b in zip(tr,tp)),changed_minus_active_sets=sum(a.active_faces!=b.active_faces for a,b in zip(tr,tm))))
                full_r,full_tr,M=p._residual(np.r_[z,x],load,parent,True);s=np.linalg.svd(J,compute_uv=False);ds=np.linalg.solve(J,-r);df=np.linalg.solve(M,-full_r)
                diagnostic=dict(evaluation_point='First Newton iterate, before roundoff-sized convergence corrections',residual_infinity=float(max(abs(r))),full_boundary_residual=float(max(abs(full_r[:p.n]))),full_reduced_material_residual_difference=float(np.linalg.norm(full_r[p.n:]-r)),full_reduced_Newton_step_absolute_difference=float(np.linalg.norm(df[p.n:]-ds)),reduced_step_norm=float(np.linalg.norm(ds)),full_reduced_Newton_step_difference=float(np.linalg.norm(df[p.n:]-ds)/max(np.linalg.norm(ds),1e-30)),minimum_singular_value=float(s[-1]),condition_number=float(s[0]/s[-1]),directional_checks=fd)
                write('linearization.json',diagnostic);print(json.dumps(dict(stage='linearization_complete',**{k:v for k,v in diagnostic.items() if k!='directional_checks'})),flush=True)
                try:t=DenseElastoplasticProblem.trial(p,load,parent);full=dict(status='CERTIFIED_EQUILIBRIUM',checks=t.report);write('full_candidate.json',t.candidate.to_dict())
                except Exception as exc:full=dict(status='UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}))
                assert parent.fingerprint()==before
            result=dict(status='DIAGNOSTIC_COMPLETED',reduced=reduced,full=full,diagnostic=diagnostic,parent_preserved=True,trace=trace,Fs=None)
        except Exception:result=dict(status='DIAGNOSTIC_ERROR',traceback=traceback.format_exc(),Fs=None)
    result.update(seconds=time.perf_counter()-start,scope='Same geometry/support/material/fixed parent. A solver failure is not collapse or an Fs bracket.');write('report.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ['diagnostic','trace']}),flush=True)


if __name__=='__main__':main()
