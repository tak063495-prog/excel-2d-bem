"""Independent parameter finite differences for the experimental MC SRM tangent."""
import hashlib,json,sys,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate
REPO=Path(__file__).resolve().parents[2];REF=REPO/'validation/elastoplastic/P8/reference';sys.path.insert(0,str(REF))
from analytic_strength import stress_strength_derivative,AnalyticStrengthFEM


def run():
    rows=[]
    for phi in [0.,5.,25.,35.]:
        base=MCParameters(14000.,.3,20.,phi,0.);parent=PlasticState();F=1.1
        for strain in [np.array([[-.002,.006],[.006,-.002]]),np.diag([-.01,-.002,.001]),np.diag([-.001,-.008,-.008])]:
            def trial(f):return integrate(strain,MCParameters(base.E,base.nu,base.c/f,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(phi))/f))),0.),parent,'plane_strain' if len(strain)==2 else 'three_dimensional')
            t=trial(F);derivative=stress_strength_derivative(base,F,parent,t);h=1e-6;plus=trial(F+h);minus=trial(F-h)
            assert plus.active_faces==t.active_faces==minus.active_faces
            fd=(plus.state.stress-minus.state.stress)/(2*h);error=float(np.linalg.norm(derivative-fd)/max(np.linalg.norm(fd),1.));assert error<1e-6,error
            rows.append(dict(phi=phi,state=t.report['state'],branch=t.report['branch'],relative_or_unit_floored_difference=error))
    manifest=json.loads((REPO/'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'));global_rows=[]
    for phi in [5.,25.,35.]:
        p=AnalyticStrengthFEM(dict(manifest['material'],c=20.,phi_deg=phi),2.);parent=p.initial();u=(p.x@np.array([[-.002,.006],[.006,-.002]]).T).ravel();F=1.1
        trials=p.evaluate(u,F,1.,parent)[1];derivative=p.strength_derivative(F,parent,trials);h=1e-6;fd=(p.evaluate(u,F+h,1.,parent)[0]-p.evaluate(u,F-h,1.,parent)[0])/(2*h)
        error=float(np.linalg.norm(derivative-fd)/np.linalg.norm(fd));assert error<1e-6,error
        global_rows.append(dict(phi=phi,relative_parameter_column_difference=error))
    return dict(material_points=rows,global_columns=global_rows,scope='Parameter derivative only at fixed active branches; no root/stability/Fs or P8 benchmark conclusion')


def main():
    out=REPO/'validation/elastoplastic/P8/regression/strength_derivative';out.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    with threadpool_limits(1):
        try:result=dict(status='PASS',detail=run())
        except Exception:result=dict(status='FAIL',traceback=traceback.format_exc())
    result.update(seconds=time.perf_counter()-start,controller_LF_sha256=hashlib.sha256((REF/'analytic_strength.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest())
    (out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps(result),flush=True)
    return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
