"""B2 actual P1/P2 BEM nonlinear roots, polynomial maps and Schur tangents."""
import hashlib,json,math,os,subprocess,time,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from elasticbem.polynomial_state import PolynomialPatch,triangle_rule,triangular_state_model
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.parallel_benchmark import benchmark_problem
from elasticbem.elastoplastic import DenseElastoplasticProblem
from elasticbem.constitutive_mc import integrate,MCParameters
from verify_elastoplastic import affine_model,mixed_model

REPO=Path(__file__).resolve().parents[2];OUT=Path(os.environ.get('P8_POLY_OUTPUT',str(REPO/'validation/elastoplastic/P8/BEM-first/B2/regression')))


def basis_check():
    rows=[]
    for degree in [1,2]:
        bary,w=triangle_rule(degree);error=0.
        for i in range(2*degree+1):
            for j in range(2*degree+1-i):
                for k in range(2*degree+1-i-j):error=max(error,abs(w@(bary[:,0]**i*bary[:,1]**j*bary[:,2]**k)-2*math.factorial(i)*math.factorial(j)*math.factorial(k)/math.factorial(i+j+k+2)))
        assert error<1e-13 and min(w)>0 and min(bary.ravel())>0
        maximum=0.
        for shift in [np.zeros(2),np.array([1e6,-2e6])]:
            cell=SupportCell(np.array([[0,0],[2,.1],[.3,1.7]])+shift);patch=PolynomialPatch(cell,degree);rng=np.random.default_rng(204);coeff={e:(a+a.T)/2 for e in patch.exponents for a in [rng.normal(size=(3,3))]};P=PolynomialStress(cell.center,coeff);fit=patch.polynomial(P.evaluate(patch.points));points=np.array([[.4,.3],[.6,.5]])+shift;difference=float(np.max(abs(P.evaluate(points)-fit.evaluate(points))));assert difference<1e-10,difference;maximum=max(maximum,difference)
        rows.append(dict(degree=degree,positive_quadrature_moment_error=error,maximum_manufactured_tensor_error=maximum,Vandermonde_condition=patch.condition))
    try:PolynomialPatch(SupportCell([[0,0],[1,0],[1,1],[0,1]]),2)
    except ValueError:pass
    else:raise AssertionError('Unimplemented native quadrilateral P2 accepted.')
    return rows


def coupled_check(degree,state):
    model,eps=affine_model(2,state);model=triangular_state_model(model,degree);model['nonlinear']=dict(method='reduced_lu',point_workers=1,max_unknowns=2000)
    problem=benchmark_problem(model);parent=problem.initial_state();before=parent.fingerprint();trial=problem.trial(.5,parent);reduced=problem.commit(parent,trial);full_trial=DenseElastoplasticProblem.trial(problem,.5,parent);full=problem.commit(parent,full_trial)
    boundary=float(np.linalg.norm(full.boundary_unknown-reduced.boundary_unknown)/np.linalg.norm(full.boundary_unknown));history=float(np.max(abs(np.array([s.plastic_strain for s in full.plastic_states])-np.array([s.plastic_strain for s in reduced.plastic_states]))));assert boundary<1e-6 and history<1e-9
    parameters=problem.bindings[0][2];expected=integrate(eps*.5,parameters,parent.plastic_states[0],state).state;maximum=max(float(np.linalg.norm(s.stress-expected.stress)/np.linalg.norm(expected.stress)) for s in reduced.plastic_states);assert maximum<1e-7,maximum
    restore=problem.restore(json.loads(json.dumps(reduced.to_dict())));assert restore.fingerprint()==reduced.fingerprint()
    rng=np.random.default_rng(781);p=rng.normal(size=problem.np)*2e-4;v=rng.normal(size=problem.np);v/=np.linalg.norm(v);res,tr,z,J=problem.reduced_residual(p,.8,parent,1e-13,True);h=1e-8
    fd=(problem.reduced_residual(p+h*v,.8,parent)[0]-problem.reduced_residual(p-h*v,.8,parent)[0])/(2*h);tangent=float(np.linalg.norm(fd-J@v)/np.linalg.norm(fd));assert tangent<1e-5,tangent
    residual_full,_,M=problem._residual(np.r_[z,p],.8,parent,True);assert np.linalg.norm(residual_full[:problem.n])<1e-10 and np.linalg.norm(residual_full[problem.n:]-res)<1e-10
    step=np.linalg.solve(J,-res);step_full=np.linalg.solve(M,-residual_full);schur=float(np.linalg.norm(step_full[problem.n:]-step)/max(np.linalg.norm(step),1e-12));assert schur<1e-6,schur
    assert parent.fingerprint()==before
    return dict(degree=degree,state=state,full_reduced_boundary_difference=boundary,full_reduced_history_maximum_difference=history,manufactured_stress_error=maximum,reduced_Jv_difference=tangent,full_Schur_step_difference=schur,physical_checks=trial.report,approximation=problem.approximation_report())


def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();rows=[]
    with threadpool_limits(1):
        try:basis=basis_check()
        except Exception:basis=dict(status='FAIL',traceback=traceback.format_exc())
        for degree in [1,2]:
            for state in ['plane_strain','plane_stress']:
                tick=time.perf_counter()
                try:r=dict(status='PASS',detail=coupled_check(degree,state))
                except Exception:r=dict(status='FAIL',degree=degree,state=state,traceback=traceback.format_exc())
                r['seconds']=time.perf_counter()-tick;rows.append(r);print(json.dumps(r),flush=True)
        for degree in [1,2]:
            for kind in ['matrix_free','material_interface']:
                tick=time.perf_counter()
                try:
                    model,_=affine_model(2,'plane_strain')
                    if kind=='material_interface':model=mixed_model('plane_strain')
                    model=triangular_state_model(model,degree);model['nonlinear']=dict(method='reduced_lu',point_workers=1,max_unknowns=2000)
                    reference=benchmark_problem(model);parent=reference.initial_state();a=reference.commit(parent,reference.trial(.5,parent))
                    if kind=='matrix_free':
                        model['nonlinear']['method']='reduced_matrix_free';other=benchmark_problem(model);p=other.initial_state();trial=other.trial(.5,p);b=other.commit(p,trial)
                        difference=float(np.linalg.norm(a.boundary_unknown-b.boundary_unknown)/np.linalg.norm(a.boundary_unknown));assert difference<1e-6
                        history=float(np.max(abs(np.array([s.plastic_strain for s in a.plastic_states])-np.array([s.plastic_strain for s in b.plastic_states]))));assert history<1e-9
                        detail=dict(boundary_difference=difference,history_maximum_difference=history,physical_checks=trial.report)
                    else:
                        trial=DenseElastoplasticProblem.trial(reference,.5,parent);b=reference.commit(parent,trial)
                        difference=float(np.linalg.norm(a.boundary_unknown-b.boundary_unknown)/np.linalg.norm(a.boundary_unknown));assert difference<1e-6
                        assert len(reference.regions)==2 and all(k==0 for k,patch,ids in reference.polynomial_groups)
                        u,t=reference.boundary_fields(a);uj=max(np.linalg.norm(u[x][i]-u[y][j]) for x,i,y,j in reference.pairs);tj=max(np.linalg.norm(t[x][i]+t[y][j]) for x,i,y,j in reference.pairs)
                        assert uj<1e-10 and tj<1e-8
                        detail=dict(full_reduced_boundary_difference=difference,interface_displacement_jump=float(uj),interface_traction_imbalance=float(tj),physical_checks=trial.report)
                    r=dict(status='PASS',degree=degree,test=kind,detail=detail)
                except Exception:r=dict(status='FAIL',degree=degree,test=kind,traceback=traceback.format_exc())
                r['seconds']=time.perf_counter()-tick;rows.append(r);print(json.dumps(r),flush=True)
    files=['polynomial_state.py','polynomial_problem.py','parallel_benchmark.py'];result=dict(status='PASS' if isinstance(basis,list) and all(r['status']=='PASS' for r in rows) else 'FAIL',basis=basis,cases=rows,seconds=time.perf_counter()-start,source_sha=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),source_hashes={f:hashlib.sha256((REPO/'source/elastic_bem_unified/elasticbem'/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in files},scope='Actual fixed triangular P1/P2 nonlinear BEM; small manufactured roots and tangents only; no slope/Fs or P8 phase PASS')
    (OUT/'report.json').write_text(json.dumps(result,indent=2),encoding='utf-8',newline='\n');return int(result['status']!='PASS')


if __name__=='__main__':raise SystemExit(main())
