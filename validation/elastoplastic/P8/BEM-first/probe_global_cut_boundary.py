"""Inspect every original line-search cut and smaller one-sided probes."""
import numpy as np
from relocate_case3 import HERE,read,write,digest,solver_provenance
from verify_srm_exploration import checked_srm
from elasticbem.strength_reduction import StrengthReduction


def main():
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';prior=base/'failed_global_tangent'
    raw=read(base/'accepted.json');data=read(prior/'iterates.json');out=base/'global_cut_boundary';out.mkdir(parents=True,exist_ok=False)
    write(out/'provenance.json',dict(**solver_provenance(__file__),iterates_hash=digest(prior/'iterates.json'),parent_hash=digest(base/'accepted.json')))
    solver=StrengthReduction(read(base/'input.json'),raw['frames'][0]['strength_factor']);parent=checked_srm(raw);solver._check(parent)
    before=parent.fingerprint();p=solver.problem;q=np.array(data['iterates'][-1]['q']);F=data['F'];rows=[]
    with solver._strength(F):
        r,local,_,J=p.reduced_residual(q,1.,parent.current.coupled,jacobian=True);d=np.linalg.solve(J,-r);norm=float(np.linalg.norm(r))
        hs=[(str(c),2.**(-c)) for c in range(36)]+[(f'1e-{i}',10.**(-i)) for i in (8,9,10,11)]
        predicted=J@d;worst=15
        for label,h in hs:
            for sign in (1.,-1.):
                a,trial,_=p.reduced_residual(q+sign*h*d,1.,parent.current.coupled);fd=(a-r)/(sign*h)
                rows.append(dict(cut=label,h=h,sign=sign,relative_derivative_error=float(np.linalg.norm(fd-predicted)/np.linalg.norm(predicted)),
                    merit_slope=float(r@fd/(r@r)),residual_norm=float(np.linalg.norm(a)),
                    armijo_decrease=bool(np.linalg.norm(a)<(1-1e-4*h)*norm) if sign==1. else None,
                    cell15_faces=trial[worst].active_faces))
    assert parent.fingerprint()==before
    write(out/'report.json',dict(status='CUT_BOUNDARY_DIAGNOSTIC_COMPLETE',F=F,Fs=None,root_residual=float(max(abs(r))),
        direction_norm=float(np.linalg.norm(d)),linear_solve_relative_residual=float(np.linalg.norm(J@d+r)/norm),cell15_faces=local[worst].active_faces,
        rows=rows,parent_preserved=True,scope='Read-only algebraic probes from the fingerprint-verified failed iterate. No physical equilibrium claim for intermediate probes or Fs conclusion.'))
    print([(x['cut'],x['merit_slope'],x['armijo_decrease'],x['cell15_faces']) for x in rows if x['sign']==1. and x['cut'] in ('22','23','24','25','26','30','35')],flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
