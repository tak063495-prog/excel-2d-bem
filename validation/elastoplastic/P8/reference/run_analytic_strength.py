"""Experimental independent-FEM controller; full physical history replay first."""
import argparse,hashlib,json,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
from threadpoolctl import threadpool_limits
from analytic_strength import AnalyticStrengthFEM
from slope_fem import TurningCandidate
from slope_history import restore,frame,save


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--resume',type=Path,required=True);parser.add_argument('--out',type=Path,required=True);parser.add_argument('--displacements',type=float,nargs='+',required=True);args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();rows=[];restored_frames=0;code=Path(__file__).with_name('analytic_strength.py');frozen=hashlib.sha256(code.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    with threadpool_limits(1):
        try:
            raw=args.resume.read_bytes();data=json.loads(raw.decode('utf-8'));(args.out/'parent.json').write_bytes(raw)
            p=AnalyticStrengthFEM(data['material'],data['grid_h']);state,rows=restore(args.out/'parent.json',p,data['grid_h']);restored_frames=len(rows);control=p.control_row([4.61182336182336,10.])
            tr=p.evaluate(state.u,state.frames[-1][0],1.,state)[1]
            F=state.frames[-1][0];h=1e-6
            analytic=p.strength_derivative(F,state,tr);fd=(p.evaluate(state.u,F+h,1.,state)[0]-p.evaluate(state.u,F-h,1.,state)[0])/(2*h)
            # At a yield kink, this two-sided finite difference is diagnostic,
            # not an asserted unique derivative; fixed-active-set tests are separate.
            diagnostic=dict(F=F,derivative_norm=float(max(abs(analytic))),central_difference_norm=float(max(abs(fd))),classification='Diagnostic at accepted yield kinks; no unique two-sided derivative assumed')
            (args.out/'derivative_at_parent.json').write_text(json.dumps(diagnostic,indent=2),encoding='utf-8',newline='\n')
            for target in args.displacements:
                candidate,report=p.displacement_trial(state,control,target)
                if hashlib.sha256(code.read_bytes().replace(b'\r\n',b'\n')).hexdigest()!=frozen:raise RuntimeError('Experimental controller source changed during run.')
                state=candidate;rows.append(frame(state,report));save(args.out/'accepted.json',p,data['grid_h'],rows)
                print(json.dumps(report),flush=True)
            result=dict(status='COMPLETED_EXPERIMENTAL_EQUILIBRIA_ONLY',Fs=None)
        except TurningCandidate as exc:result=dict(status='CERTIFIED_TURNING_CANDIDATE',candidate=exc.report,Fs=None)
        except Exception:result=dict(status='UNDETERMINED',traceback=traceback.format_exc(),Fs=None)
    result.update(seconds=time.perf_counter()-start,accepted_frames=len(rows),restored_frames=restored_frames,new_accepted_frames=len(rows)-restored_frames,controller_LF_sha256=frozen,scope='Experimental fixed-active-set parameter derivative; independent global FEM; shared MC point law; no Fs or P8 approval')
    (args.out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(result),flush=True)
    return int(result['status']=='UNDETERMINED')


if __name__=='__main__':raise SystemExit(main())
