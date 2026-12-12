"""Excel launcher: preserve the complete solver record and write a small TSV.

Python is an explicit dependency of this optional elastoplastic extension.
The original VBA elastic solver remains separately available.
"""
import os,sys,json,traceback
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))


def summary(result):
    interval=result.get('safety_factor_interval') or {}
    return dict(status=result.get('status','UNRESOLVED'),
                flow_model=interval.get('flow_model',result.get('flow_model','direct')),
                passing=interval.get('numerically_passing_factor'),
                upper=interval.get('analytical_surface_upper'),
                estimate=interval.get('estimate'),width=interval.get('width'),
                bound_roundoff_adjusted=bool(interval and interval.get('accepted_trial_factor',interval['numerically_passing_factor'])>interval['numerically_passing_factor']),
                qualified=interval.get('qualified',False),source_sha256=result.get('source_sha256',''),
                interpretation=interval.get('interpretation',result.get('error',result.get('interpretation',''))))


def write_summary(output,result):
    report=summary(result)
    text=''.join(str(k)+'\t'+('' if v is None else str(v)).replace('\t',' ').replace('\r',' ').replace('\n',' ')+'\n' for k,v in report.items())
    temporary=output/'excel_summary.tsv.tmp';temporary.write_text(text,encoding='utf-16')
    temporary.replace(output/'excel_summary.tsv')


def main():
    if '--out' not in sys.argv:raise ValueError('--out is required')
    output=Path(sys.argv[sys.argv.index('--out')+1]);failed=None
    if output.exists():raise SystemExit('Output folder already exists; previous results were preserved.')
    try:
        from run_plastic import main as solve
        solve()
    except (Exception, SystemExit) as error:
        failed=error
        output.mkdir(parents=True,exist_ok=True)
        (output/'launcher_error.txt').write_text(traceback.format_exc(),encoding='utf8')
    path=output/'result.json'
    if failed or not path.exists():
        result=dict(status='UNRESOLVED_LAUNCHER',global_safety_factor=None,error=str(failed or 'No result record'))
        if not path.exists():path.write_text(json.dumps(result,indent=2),encoding='utf8')
    else:result=json.loads(path.read_text(encoding='utf-8-sig'))
    # FSO Unicode text stream is UTF-16; remove record delimiters from text.
    write_summary(output,result)
    if failed:raise SystemExit(2)


if __name__=='__main__':main()
