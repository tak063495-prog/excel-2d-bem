"""Recheck corner witnesses with general P2 source integration and full replay."""
import hashlib,json,sys,time,traceback
from pathlib import Path
REPO=Path(__file__).resolve().parents[4];sys.path.insert(0,str(REPO/'source/elastic_bem_unified'))
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate
from elasticbem.elastoplastic import _elastic_strain
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.precision import fields,QuadraturePolicy
from plot_cases import decode


def main():
    root=REPO/'validation/elastoplastic/P8/BEM-first';out=root/'B1/corner_P2_crosscheck';out.mkdir(exist_ok=True);rows=[]
    with threadpool_limits(1):
        for case in [1,2,3,4]:
            tick=time.perf_counter()
            try:
                witness_dir=root/f'B1/Case{case}_corner_witness';witness=json.loads((witness_dir/'report.json').read_text(encoding='utf-8'));expected=json.loads((witness_dir/'frames.json').read_text(encoding='utf-8'));provenance=json.loads((witness_dir/'provenance.json').read_text(encoding='utf-8'));folder=Path(provenance['input_folder'])
                assert all(hashlib.sha256((folder/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h for name,h in provenance['input_hashes'].items())
                model=json.loads((folder/'input.json').read_text(encoding='utf-8'));data=json.loads((folder/'accepted.json').read_text(encoding='utf-8'));spec=model['regions'][0];m=spec['material'];mesh=Mesh(spec['vertices'],spec['elements'],2,2,model.get('integration'));cells=[SupportCell(s['vertices']) for s in spec['plastic_support']];q=np.array(witness['points']);owners=witness['owner_cells'];history=[PlasticState() for p in q];maximum=0.;difference=0.;checks=[]
                for previous,f in zip(expected,data['frames'][1:]):
                    F=f['strength_factor'];load=f['coupled']['factors'][-1];par=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),m.get('psi_deg',0.));gps=[PlasticState.from_dict(s) for s in f['coupled']['plastic_states']];sources=[]
                    for cell,state in zip(cells,gps):
                        P=par.elastic.stress(state.plastic_strain)
                        if np.any(P):sources.append((cell,PolynomialStress(cell.center,{(0,0):P})))
                    mesh.plastic_sources=tuple(sources);u,t=decode(mesh,spec,f);mat=Material(E=m['E'],nu=m['nu'],gamma=m['gamma']*load,dimension=2,state=model['state'],log_reference=m.get('log_reference',1.));uv,stress,reports=fields(q,mesh,mat,u,t,QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000));assert all(r['converged'] for r in reports)
                    delta=float(np.linalg.norm(stress-previous['stress'])/max(1.,np.linalg.norm(stress)));difference=max(difference,delta);assert delta<1e-7,delta
                    errors=[];yield_lower=[]
                    for j,(s,owner,report) in enumerate(zip(stress,owners,reports)):
                        P=par.elastic.stress(gps[owner].plastic_strain);strain=_elastic_strain(s+P,par.elastic);trial=integrate(strain[:2,:2],par,history[j],model['state']);history[j]=trial.state;scale=max(1.,par.c,np.linalg.norm(s));y=max(0.,float(max(par.yield_normals@np.linalg.eigvalsh(s)[::-1]-par.intercept)));epsilon=np.linalg.norm(report['error_estimate'][2:]);uncertainty=max(np.linalg.norm(n) for n in par.yield_normals)*epsilon;error=float((max(y,np.linalg.norm(trial.state.stress-s))+uncertainty)/scale);errors.append(error);yield_lower.append(float(max(0.,y-uncertainty)/(scale+epsilon)));maximum=max(maximum,error)
                    checks.append(dict(step=previous['step'],F=F,gravity=load,relative_errors=errors,yield_violation_minus_estimated_uncertainty=yield_lower,analytic_P2_stress_difference=delta))
                assert maximum>.01 and abs(maximum-witness['maximum_relative_error'])<1e-6
                row=dict(status='PASS_WITNESS_REPRODUCED',case=case,maximum_monitor_indicator=maximum,maximum_analytic_P2_stress_difference=difference,replayed_frames=len(checks),checks=checks,scope='Fresh general P2 sources agree with analytic P0 sources at the selected points; finite-point gate failure, no continuum bound or Fs.')
            except Exception:row=dict(status='FAIL',case=case,traceback=traceback.format_exc())
            row['seconds']=time.perf_counter()-tick;rows.append(row);print(json.dumps({k:v for k,v in row.items() if k!='checks'}),flush=True)
    result=dict(status='PASS' if all(r['status']=='PASS_WITNESS_REPRODUCED' for r in rows) else 'FAIL',cases=rows,driver_LF_sha256=hashlib.sha256(Path(__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest());(out/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
