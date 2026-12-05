"""P8 explicit coefficient roundoff budgets with unchanged physical certificates."""
import hashlib,json,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.benchmarks import cylinder_model
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.adaptive_geometry import refine_cell
from elasticbem.plastic_matrices import constant_source_matrices
from elasticbem.plastic_integrals import source_fields
from elasticbem.constitutive_mc import tensor
from elasticbem.material import Material
from elasticbem.benchmark_problem import BenchmarkProblem
from elasticbem.elastoplastic import NonlinearError
from verify_elastoplastic import affine_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=Path(os.environ.get('P8_OUTPUT',str(REPO/'validation/elastoplastic/P8/regression')))/'coefficient_budget'

def matrix_comparison():
    model=cylinder_model(16,16,boundary_h=1000.);cells=[]
    for i,old in enumerate(model['regions'][0]['plastic_support']):
        cell=SupportCell(old['vertices'])
        cells.extend(refine_cell(cell) if i<64 else [cell])
    query=np.array([cells[i].center for i in [0,4,28,40,64,255,384,600,767]]);mat=Material(30000.,.3,2,'plane_strain',2.);rows=[]
    for i in [0,40,255]:
        cell=cells[i];u,e,reports=constant_source_matrices(query,cell,mat,[0,1,2,3],gradient=True,stress_atol=1e-7)
        inside=np.all((query-cell.vertices[0])@cell.equations[:,:2].T+cell.equations[:,2]<0,axis=1);max_u=0.;max_s=0.
        for col,j in enumerate([0,1,2,3]):
            P=PolynomialStress(cell.center,{(0,0):tensor(np.eye(6)[j])*mat.E});reference=source_fields(query,cell,P,mat)
            actual=mat.stress(e[:,:,:,col])-inside[:,None,None]*P.effective(mat).coefficients[(0,0)]
            du=np.linalg.norm(u[:,:,col]-reference.displacement,axis=1);ds=np.linalg.norm(actual-reference.stress,axis=(1,2))
            assert np.all(du<=1e-13+1e-8*np.linalg.norm(reference.displacement,axis=1)),du
            assert np.all(ds<=1e-8+1e-6*np.linalg.norm(reference.stress,axis=(1,2))),ds
            max_u=max(max_u,float(max(du)));max_s=max(max_s,float(max(ds)))
        rows.append(dict(cell=i,points=len(query),maximum_displacement_difference=max_u,maximum_stress_difference=max_s,coefficient_budget=1e-7,methods=sorted(set(r.get('method','numerical') for r in reports))))
    return rows

def physical_gate():
    model,_=affine_model(2,'plane_strain');model['nonlinear']=dict(method='reduced_lu',source_coefficient_stress_atol=1e-7)
    p=BenchmarkProblem(model);parent=p.initial_state();trial=p.trial(1.,parent);assert trial.report['converged']
    # An inaccurate map must still fail the fresh physical certificate.
    broken=BenchmarkProblem(model);broken.R[2,3]+=.1;broken.S[2,3]+=.1;before=parent.fingerprint()
    try:broken.trial(1.,parent)
    except NonlinearError as exc:
        assert exc.code=='PHYSICAL_RESIDUAL_UNMET',exc.code
        assert parent.fingerprint()==before
        return dict(valid_map_checks=trial.report,corrupted_map_rejected=exc.code,corrupted_physical_checks=exc.report,parent_preserved=True)
    raise AssertionError('Incorrect coefficient map bypassed the physical residual gate.')

def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();rows=[]
    with threadpool_limits(1):
        for name,fn in [('independent_P2_integrals',matrix_comparison),('unchanged_physical_gate',physical_gate)]:
            try:row=dict(test=name,status='PASS',detail=fn())
            except Exception:row=dict(test=name,status='FAIL',traceback=traceback.format_exc())
            rows.append(row);print(json.dumps(row),flush=True)
    report=dict(status='PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',tests=rows,seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={str(p.relative_to(REPO)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (ROOT/'elasticbem').glob('*.py')})
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8',newline='\n')
    return int(report['status']!='PASS')
if __name__=='__main__':raise SystemExit(main())
