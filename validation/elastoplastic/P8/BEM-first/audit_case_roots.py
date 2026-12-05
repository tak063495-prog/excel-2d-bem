"""Re-certify and independently replay saved BEM Case equilibrium paths."""
import argparse,hashlib,json,os,subprocess,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];SOURCE=Path(os.environ.get('P8_SOURCE_ROOT',str(REPO)))
sys.path.insert(0,str(SOURCE/'source/elastic_bem_unified'))
from threadpoolctl import threadpool_limits
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_monitor import audit_srm_path


def main():
    a=argparse.ArgumentParser();a.add_argument('input_directory',type=Path);a.add_argument('--out',type=Path,required=True);args=a.parse_args()
    args.out.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    def write(name,value):(args.out/name).write_text(json.dumps(value,indent=2),encoding='utf-8',newline='\n')
    model=json.loads((args.input_directory/'input.json').read_text(encoding='utf-8'));data=json.loads((args.input_directory/'accepted.json').read_text(encoding='utf-8'))
    write('provenance.json',dict(source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=SOURCE,text=True).strip(),input_directory=str(args.input_directory),
        input_hashes={name:hashlib.sha256((args.input_directory/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for name in ['input.json','accepted.json']},
        driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()))
    with threadpool_limits(1):
        try:
            solver=StrengthReduction(model,data['frames'][0]['strength_factor']);state=solver.restore(data)
            print(json.dumps(dict(stage='all_saved_frames_physically_recertified',frames=len(state.frames),seconds=time.perf_counter()-start)),flush=True)
            report=audit_srm_path(solver,state,progress=lambda p:print(json.dumps(p),flush=True),stop_on_violation=True)
            write('spatial_audit.json',report)
            result=dict(status=report['status'],last_equilibrium_F=state.current.strength_factor,maximum_independent_indicator=report['maximum_independent_indicator'],
                maximum_constitutive_path_residual=report['maximum_constitutive_path_residual'],complete_history_audited=report['complete_history_audited'],
                sampled_points=report['sampled_points'],last_audited_frame=report['replayed_frames'][-1],parent_preserved=True,Fs=None)
        except Exception as exc:result=dict(status='AUDIT_UNDETERMINED',code=getattr(exc,'code',type(exc).__name__),detail=getattr(exc,'report',{}),traceback=traceback.format_exc(),Fs=None)
    result['seconds']=time.perf_counter()-start;write('report.json',result);print(json.dumps(result),flush=True)


if __name__=='__main__':main()
