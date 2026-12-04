"""Rotating-flow regression for cumulative benchmark plastic dissipation."""
import hashlib,json,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate,commit_trial
from elasticbem.plastic_support import SupportCell
from elasticbem.benchmark_history import plastic_work_increment

REPO=Path(__file__).resolve().parents[2]


def run():
    cell=SupportCell([[0,0],[1,0],[1,1],[0,1]]);parameters=MCParameters(1000.,.25,1.,0.,0.);parent=PlasticState();initial=parent.fingerprint();work=0.;rows=[]
    for angle in [0.,np.pi/4]:
        R=np.array([[np.cos(angle),-np.sin(angle),0.],[np.sin(angle),np.cos(angle),0.],[0.,0.,1.]])
        stress=R@np.diag([3.,-3.,0.])@R.T;strain=parent.plastic_strain+stress/(2*parameters.elastic.mu)
        trial=integrate(strain,parameters,parent,'three_dimensional');candidate=commit_trial(parent,trial);before=parent.fingerprint();after=candidate.fingerprint()
        increment=plastic_work_increment([cell],[parent],[candidate]);exact=2*parameters.c*sum(trial.multipliers)*cell.measure
        assert abs(increment-exact)<1e-12 and parent.fingerprint()==before and candidate.fingerprint()==after
        work+=increment;rows.append(dict(angle_rad=angle,increment=increment,independent_yield_multiplier_work=float(exact)));parent=candidate
    endpoint=float(cell.measure*np.sum(parent.stress*parent.plastic_strain));assert endpoint<.6*work,(endpoint,work)
    before=parent.fingerprint();trial=integrate(parent.plastic_strain+parent.stress/(4*parameters.elastic.mu),parameters,parent,'three_dimensional');candidate=commit_trial(parent,trial);unload=plastic_work_increment([cell],[parent],[candidate]);assert unload==0 and parent.fingerprint()==before
    try:plastic_work_increment([cell],[],[candidate])
    except ValueError:pass
    else:raise AssertionError('Mismatched history silently truncated.')
    return dict(rotating_plastic_steps=rows,cumulative_dissipation=work,endpoint_stress_total_plastic_strain=endpoint,elastic_unload_increment=unload,mismatched_history_rejected=True,scope='Exact associated Tresca multiplier work under rotating flow; endpoint proxy is demonstrably different; no solver tolerance changes')


def main():
    out=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'benchmark_history';out.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    try:result=dict(status='PASS',detail=run())
    except Exception:result=dict(status='FAIL',traceback=traceback.format_exc())
    code=REPO/'source/elastic_bem_unified/elasticbem/benchmark_history.py';result.update(seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_LF_sha256=hashlib.sha256(code.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
    result['driver_LF_sha256']=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    (out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(result),flush=True)
    return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
