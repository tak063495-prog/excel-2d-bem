"""P6 nonuniform plastic column against a scalar constrained-stress solution.

The reference uses equilibrium sigma_xx=-gamma*f*(1-x), zero lateral
strain, Tresca clipping and 1D quadrature. It calls no production material
return, BEM kernel or plastic-source integration.
"""
import argparse,copy,json,time,traceback
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from threadpoolctl import threadpool_limits
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.adaptive_problem import AdaptiveProblem
from elasticbem.adaptive_boundary import align_boundary
from verify_gravity import column_model

ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=REPO/'validation/elastoplastic/P6/column'


def reference(x,factors,E=30000.,nu=.3,c=2.,gamma=20.):
    mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu));a=lam+2*mu;bulk=lam+2*mu/3
    ep=0.;work=0.;eps=0.;v=h=0.
    for f in factors:
        v=-gamma*f*(1-x);eps=(v+2*mu*ep)/a;h=lam*eps+mu*ep
        if h-v>2*c:h=v+2*c;eps=(v+4*c/3)/bulk
        elif h-v < -2*c:h=v-2*c;eps=(v-4*c/3)/bulk
        new_ep=eps-(v-2*nu*h)/E;work+=2*c*abs(new_ep-ep);ep=new_ep
    return np.diag([v,h,h]),eps,ep,work


def exact(points,factors):
    stress=np.array([reference(x[0],factors)[0] for x in points]);u=np.zeros((len(points),2))
    breaks=sorted({1-7/(20*f) for f in factors if f>0 and 0<1-7/(20*f)<1})
    for i,p in enumerate(points):u[i,0]=quad(lambda x:reference(x,factors)[1],0,p[0],points=[x for x in breaks if x<p[0]],epsabs=1e-13,epsrel=1e-10,limit=300)[0]
    work=quad(lambda x:reference(x,factors)[3],0,1,points=breaks,epsabs=1e-13,epsrel=1e-10,limit=300)[0]
    return u,stress,work


def uniform_model(model,n):
    result=copy.deepcopy(model)
    result['regions'][0]['plastic_support']=[dict(vertices=[[i/n,0],[(i+1)/n,0],[(i+1)/n,1],[i/n,1]],id=f'uniform:{i}',level=0) for i in range(n)]
    return align_boundary(result)[0]


def differences(actual,expected):
    return {name:float(np.linalg.norm(a-b)/max(np.linalg.norm(b),floor)) for name,a,b,floor in zip(['u','stress','plastic_work'],actual,expected,[1e-12,1.,1e-10])}


def run():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter();records=[]
    model=column_model(2,'plane_strain');model['regions'][0]['material'].update(model='mohr_coulomb',c=2.,phi_deg=0.,psi_deg=0.)
    model['adaptive_support']=dict(enabled=True,max_levels=8,max_cells=180,response_samples=8,audit_samples=4)
    factors=[.5,.2,.5];model['load_steps']=factors
    (OUT/'input.json').write_text(json.dumps(model,indent=2),encoding='utf-8')
    solver=AdaptiveSolver(model,progress=lambda d:print(json.dumps(d),flush=True));parent=solver.initial_state()
    points=np.c_[np.array([.013,.097,.211,.317,.433,.587,.733,.913]),np.full(8,.47)]
    for factor in factors:
        before=parent.fingerprint();trial=solver.trial(factor,parent);assert before==parent.fingerprint();parent=solver.commit(parent,trial)
        fields=solver._fields(trial.problem,parent.current,{0:points})[0];actual=(fields[0],fields[1],parent.work[-1]);expected=exact(points,parent.factors)
        errors=differences(actual,expected);assert max(errors.values())<=.01,errors
        records.append(dict(factor=factor,cells=trial.problem.m,analytic_relative_errors=errors,report=trial.report))
        (OUT/'checkpoint.json').write_text(json.dumps(parent.to_dict(),indent=2),encoding='utf-8')
        print(json.dumps(dict(stage='analytic reference passed',factor=factor,errors=errors)),flush=True)
    restored=solver.restore(json.loads((OUT/'checkpoint.json').read_text(encoding='utf-8')));assert restored.fingerprint()==parent.fingerprint()
    # Independent uniformly fine support grid, identical loads and physics.
    dense=AdaptiveProblem(uniform_model(solver.initial.model,81));state=dense.initial_state();work=0.
    for factor in factors:
        trial=dense.trial(factor,state);new=dense.commit(state,trial);work+=solver._work_increment(dense,state,new);state=new
    fine_fields=solver._fields(dense,state,{0:points})[0];fine=(fine_fields[0],fine_fields[1],work)
    adaptive_errors=differences(actual,fine);fine_errors=differences(fine,expected)
    assert max(adaptive_errors.values())<=.01,adaptive_errors
    assert max(fine_errors.values())<=.01,fine_errors
    report=dict(status='PASS',reference='independent 1D equilibrium/Tresca clipping and scalar quadrature',records=records,
                uniform_cells=81,adaptive_vs_uniform=adaptive_errors,uniform_vs_analytic=fine_errors,restart_bitwise_equal=True,seconds=time.perf_counter()-start)
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,default=OUT);OUT=parser.parse_args().out
    with threadpool_limits(1):run()
