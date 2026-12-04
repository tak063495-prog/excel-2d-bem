"""Displacement continuation on frozen BEM histories with unresolved-limit guards."""
import argparse
import numpy as np
from threadpoolctl import threadpool_limits
from relocate_case3 import HERE,read,write,solver_provenance
from elasticbem.strength_reduction import StrengthReduction
from elasticbem.srm_continuation import displacement_trial


def run(label,steps):
    base=HERE/'refinement'/label;model=read(base/'input.json');checkpoint=read(base/'accepted.json')
    folder=HERE/'srm_acceptance_v2/branch_trials'/label;folder.mkdir(parents=True,exist_ok=False)
    write(folder/'input.json',model);write(folder/'provenance.json',solver_provenance(__file__))
    solver=StrengthReduction(model,checkpoint['frames'][0]['strength_factor']);state=solver.restore(checkpoint)
    problem=solver.problem;u,_=problem.boundary_fields(state.current.coupled);mesh=problem.regions[0]['mesh']
    free=np.flatnonzero(~problem.regions[0]['mask'][:,1]);index=int(free[np.argmin(u[0][free,1])])
    point=mesh.x[index].tolist();region=problem.regions[0]['name'];increment=max(.001,.01*abs(u[0][index,1]))
    history=[];attempts=[];failure=None
    write(folder/'control.json',dict(point=point,component=1,selection='Most downward free boundary field node in the frozen accepted state.',
        initial_increment=increment,maximum_increment=.05,minimum_increment=1e-5,trial_budget=steps,reference_Fs_used=False))
    for _ in range(steps):
        current=problem.length*float(state.current.coupled.boundary_unknown[2*index+1])
        target=current-increment;before=state.fingerprint();parent=state
        try:
            trial=displacement_trial(solver,state,region,point,1,target)
            state=solver.commit(state,trial)
            with solver._strength(state.current.strength_factor):
                q=problem.plastic_vector(state.current.coupled.plastic_states)
                _,local,_,J=problem.reduced_residual(q,1.,parent.current.coupled,jacobian=True)
            singular=np.linalg.svd(J,compute_uv=False);sign,logdet=np.linalg.slogdet(J)
            row=dict(F=state.current.strength_factor,target=target,increment=increment,physical=trial.report,
                tangent_minimum_singular=float(singular[-1]),tangent_condition=float(singular[0]/max(singular[-1],1e-300)),
                tangent_determinant_sign=float(sign),tangent_logabsdet=float(logdet),
                active_faces=[t.active_faces for t in local])
            history.append(row);write(folder/'accepted.json',state.to_dict());write(folder/'path.json',history)
            increment=min(.05,increment*1.5);print(label,target,state.current.strength_factor,'ACCEPTED',flush=True)
        except Exception as exc:
            assert before==state.fingerprint()
            detail=dict(target=target,increment=increment,code=getattr(exc,'code',type(exc).__name__),error=str(exc),detail=getattr(exc,'report',{}),parent_preserved=True)
            attempts.append(detail);write(folder/'attempts.json',attempts)
            if detail['code']=='STRENGTH_TURNING_CANDIDATE':failure=detail;break
            increment/=2
            if increment<1e-5:failure=detail;break
    write(folder/'report.json',dict(status='TURNING_CANDIDATE' if failure and failure['code']=='STRENGTH_TURNING_CANDIDATE' else 'UNDETERMINED',
        Fs=None,accepted_steps=len(history),last_accepted_F=state.current.strength_factor,failure=failure,
        scope='Certified connected equilibrium trials and tangent diagnostics. Nonlinear failure, determinant changes across nonsmooth branches, and a turning candidate do not independently certify Fs.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--label',default='Case3-corrected-L5');parser.add_argument('--steps',type=int,default=20);args=parser.parse_args()
    with threadpool_limits(1):run(args.label,args.steps)
