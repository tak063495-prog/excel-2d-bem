"""Analytic KKT Jv and an independent fixed-cell strength oracle."""
import numpy as np
from relocate_case3 import HERE,write,solver_provenance
from verify_srm_continuation import reference
from verify_parallel_benchmark import column
from elasticbem.strength_reduction import StrengthReduction
from complementarity_strength_trial import equations,trial
from elasticbem.benchmarks import split_virgin_support
from elasticbem.parallel_benchmark import benchmark_problem


def main():
    solver=StrengthReduction(column(2.),.5);parent=solver.initial_state()
    for kind,F in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:parent,_=solver.advance(kind,F,parent)
    with solver._strength(2.):
        evaluate,x=equations(solver.problem,parent.current.coupled)
        rng=np.random.default_rng(281);x[solver.problem.np:]=rng.uniform(1e-6,1e-5,6*solver.problem.m)
        r,J=evaluate(x,True);v=rng.normal(size=len(x));v/=np.linalg.norm(v);h=1e-8
        fd=(evaluate(x+h*v)-evaluate(x-h*v))/(2*h)
        error=float(np.linalg.norm(fd-J@v)/max(np.linalg.norm(J@v),1e-20));assert error<1e-5,error
    before=parent.fingerprint();attempt=trial(solver,parent,2.);candidate=solver.commit(parent,attempt)
    _,stress,ep=reference(2.);actual=candidate.current.coupled.plastic_states[0]
    np.testing.assert_allclose(actual.stress,stress,rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(actual.plastic_strain,ep,rtol=1e-8,atol=1e-10)
    assert parent.fingerprint()==before
    try:solver.commit(candidate,attempt)
    except ValueError:pass
    else:raise AssertionError('Stale parent accepted.')
    frictional=column(2.);frictional['regions'][0]['material']['phi_deg']=30.
    fs=StrengthReduction(frictional,.5);fp=fs.initial_state()
    for kind,F in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:fp,_=fs.advance(kind,F,fp)
    ft=trial(fs,fp,4.);fc=fs.commit(fp,ft)
    angle=np.arctan(np.tan(np.pi/6)/4);cohesion=2/4;vertical=-10.;E=30000.;nu=.3
    horizontal=((1-np.sin(angle))*vertical+2*cohesion*np.cos(angle))/(1+np.sin(angle))
    bulk=E/(3*(1-2*nu));mu=E/(2*(1+nu));lame=bulk-2*mu/3
    strain=(2*horizontal+vertical)/(3*bulk);plastic=((lame+2*mu)*strain-vertical)/(2*mu)
    np.testing.assert_allclose(fc.current.coupled.plastic_states[0].stress,np.diag([horizontal,vertical,horizontal]),rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(fc.current.coupled.plastic_states[0].plastic_strain,np.diag([-plastic/2,plastic,-plastic/2]),rtol=1e-8,atol=1e-10)
    for invalid in (True,0,-1,1.5,1001):
        try:trial(fs,fp,4.,invalid)
        except ValueError:pass
        else:raise AssertionError('Invalid evaluation budget accepted.')
    oblique=column(2.);oblique['gravity_direction']=[.2,-.98];region=oblique['regions'][0];region['material']['phi_deg']=30.
    region['plastic_support']=[child for spec in region['plastic_support'] for child in split_virgin_support(spec)]
    problem=benchmark_problem(oblique);ev,w=equations(problem,problem.initial_state());w[:problem.np]=rng.normal(0.,1e-5,problem.np);w[problem.np:]=rng.uniform(1e-6,1e-5,6*problem.m)
    _,jac=ev(w,True);v=rng.normal(size=len(w));v/=np.linalg.norm(v);fd=(ev(w+h*v)-ev(w-h*v))/(2*h)
    rotation_error=float(np.linalg.norm(fd-jac@v)/np.linalg.norm(jac@v));rotation_coupling=float(np.linalg.norm(jac[:problem.np,:problem.np]-np.eye(problem.np)))
    assert rotation_error<1e-5 and rotation_coupling>1e-8,(rotation_error,rotation_coupling)
    out=HERE/'srm_acceptance_v2/branch_trials/complementarity_regression';out.mkdir(parents=True,exist_ok=True)
    write(out/'report.json',dict(status='PASS',Jv_relative_error=error,rotation_Jv_relative_error=rotation_error,
        rotation_coupling_exercised=rotation_coupling,independent_oracle_F=2.,frictional_oracle_F=4.,frictional_detail=ft.report,
        detail=attempt.report,parent_preserved=True,stale_parent_rejected=True,invalid_budgets_rejected=True))
    write(out/'provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
