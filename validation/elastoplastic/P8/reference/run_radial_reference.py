"""Cross-check the analytic circular reference with a separate radial weak form."""
import hashlib,json,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
from radial_tresca import RadialTresca
from elasticbem.benchmarks import cylinder_reference


def main():
    out=REPO/'validation/elastoplastic/P8/probes/independent_radial_FE';out.mkdir(parents=True,exist_ok=True);start=time.perf_counter();rows=[]
    with threadpool_limits(1):
        try:
            radii=np.array([1.07,1.22,1.43,1.68,1.82]);reference=cylinder_reference(radii,10.);expected=np.c_[reference['radial_stress'],reference['hoop_stress'],reference['axial_stress']]
            def density(r):
                q=cylinder_reference([r],10.);epsp=q['radial_displacement'][0]/r-(q['hoop_stress'][0]-.3*(q['radial_stress'][0]+q['axial_stress'][0]))/30000.
                return np.pi*10.*epsp*r
            exact_work=quad(density,1.,reference['plastic_radius'],epsabs=1e-13,epsrel=1e-11)[0]
            for n in [64,128,256]:
                p=RadialTresca(n);state=p.initial();frames=[];steps=[]
                for pressure in [5.,7.5,9.,10.]:state,report=p.trial(pressure,state);frames.append(state[0].copy());steps.append(report)
                accumulated_work=sum(step['plastic_dissipation_increment'] for step in steps)
                assert abs(accumulated_work-steps[-1]['plastic_work'])<1e-12
                u,stress=p.field_history(radii,frames);row=dict(elements=n,material_points=3*n,steps=steps,radial_displacement=u.tolist(),stress=stress.tolist(),displacement_relative_error=float(np.linalg.norm(u-reference['radial_displacement'])/np.linalg.norm(reference['radial_displacement'])),stress_relative_error=float(np.linalg.norm(stress-expected)/np.linalg.norm(expected)),plastic_work_relative_error=abs(steps[-1]['plastic_work']-exact_work)/exact_work)
                q=cylinder_reference(p.points,10.);gauss_expected=np.c_[q['radial_stress'],q['hoop_stress'],q['axial_stress']];gauss_stress=np.array([np.diag(s.stress) for s in state[1]]);weight=p.weights.ravel()
                row['volume_weighted_Gauss_stress_relative_error']=float(np.sqrt(np.sum(weight[:,None]*(gauss_stress-gauss_expected)**2)/np.sum(weight[:,None]*gauss_expected**2)))
                row['cumulative_plastic_dissipation']=accumulated_work
                row['dissipation_relative_error']=abs(accumulated_work-exact_work)/exact_work
                rows.append(row);print(json.dumps(row),flush=True)
            assert rows[-1]['stress_relative_error']<.01 and rows[-1]['displacement_relative_error']<.01 and rows[-1]['plastic_work_relative_error']<.01
            result=dict(status='PASS_REFERENCE_CROSSCHECK_ONLY',cases=rows,reference_plastic_work=exact_work)
        except Exception:result=dict(status='FAIL',cases=rows,traceback=traceback.format_exc())
    result.update(seconds=time.perf_counter()-start,source_hashes={name:hashlib.sha256(Path(__file__).with_name(name).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for name in ['radial_tresca.py','run_radial_reference.py']},scope='Separate 1D radial weak-form mesh/quadrature; shared exact MC local law. Exact circle geometry, unlike faceted BEM. Cross-check of analytic fields/work only, not BEM or full P8 PASS.')
    (out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');print(json.dumps({k:v for k,v in result.items() if k!='cases'}),flush=True)
    return int(result['status']=='FAIL')


if __name__=='__main__':raise SystemExit(main())
