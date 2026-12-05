"""Independent frictional/nonfrictional column oracles for local-flow seeds."""
import numpy as np
from relocate_case3 import HERE,write,solver_provenance,digest
from verify_parallel_benchmark import column
from elasticbem.strength_reduction import StrengthReduction
from complementarity_strength_trial import trial


def main(output=None):
    out=output or HERE/'srm_acceptance_v2/branch_trials/warm_complementarity_regression'
    out.mkdir(parents=True,exist_ok=output is None)
    rows=[]
    for phi,F in ((0.,2.),(30.,4.)):
        model=column(2.);model['regions'][0]['material']['phi_deg']=phi;solver=StrengthReduction(model,.5);parent=solver.initial_state()
        for kind,f in [('gravity',.25),('gravity',.5),('gravity',1.),('strength',1.)]:parent,_=solver.advance(kind,f,parent)
        before=parent.fingerprint();attempt=trial(solver,parent,F,warm_start=True);state=solver.commit(parent,attempt)
        angle=np.arctan(np.tan(np.deg2rad(phi))/F);v=-10.;E=30000.;nu=.3;c=2/F
        H=((1-np.sin(angle))*v+2*c*np.cos(angle))/(1+np.sin(angle));K=E/(3*(1-2*nu));mu=E/(2*(1+nu));lam=K-2*mu/3
        strain=(2*H+v)/(3*K);ep=((lam+2*mu)*strain-v)/(2*mu);actual=state.current.coupled.plastic_states[0]
        np.testing.assert_allclose(actual.stress,np.diag([H,v,H]),rtol=1e-8,atol=1e-8)
        np.testing.assert_allclose(actual.plastic_strain,np.diag([-ep/2,ep,-ep/2]),rtol=1e-8,atol=1e-10)
        cold=trial(solver,parent,F);cold_state=solver.commit(parent,cold).current.coupled.plastic_states[0]
        np.testing.assert_allclose(cold_state.stress,actual.stress,rtol=1e-8,atol=1e-8)
        np.testing.assert_allclose(cold_state.plastic_strain,actual.plastic_strain,rtol=1e-8,atol=1e-10)
        try:trial(solver,parent,F,warm_start=1)
        except ValueError:pass
        else:raise AssertionError('Nonboolean initialization flag accepted.')
        assert parent.fingerprint()==before
        rows.append(dict(phi=phi,F=F,detail=attempt.report,cold_detail=cold.report))
    write(out/'report.json',dict(status='PASS',rows=rows,parent_preserved=True,helper_hash=digest(HERE/'complementarity_strength_trial.py')))
    write(out/'provenance.json',solver_provenance(__file__))


if __name__=='__main__':
    import argparse
    from pathlib import Path
    from threadpoolctl import threadpool_limits
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path);args=parser.parse_args()
    with threadpool_limits(1):main(args.out)
