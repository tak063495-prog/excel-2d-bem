"""Independent MC isotropic hardening prototype; alpha=sum plastic multipliers.

Yield intercept is k0 + H*alpha (kPa), so H has stress units. This diagnostic
owns alpha separately from production PlasticState's equivalent strain.
"""
from itertools import combinations
import numpy as np
from localization_diagnostics import HERE,OUT,read,write
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate


def advance(strain,par,parent,alpha,H):
    trial=par.elastic.stress(strain-parent.plastic_strain)
    s,V=np.linalg.eigh(trial);s=s[::-1];V=V[:,::-1]
    F=par.yield_normals;G=par.flow_normals;C=par.principal_C;k=par.intercept+H*alpha
    if np.max(F@s-k)<=1e-10*max(1.,np.linalg.norm(s)):
        return PlasticState(strain,parent.plastic_strain,trial,parent.equivalent_plastic_strain,parent.step+1),alpha,dict(active=0,multipliers=[0.]*6)
    for count in (1,2,3):
        for ids in combinations(range(6),count):
            f=F[list(ids)];g=G[list(ids)];K=f@C@g.T+H*np.ones((count,count))
            if np.linalg.matrix_rank(K)<count:continue
            lam=np.linalg.solve(K,f@s-k)
            if min(lam)<-1e-12:continue
            lam=np.maximum(lam,0.);new=s-C@g.T@lam;next_alpha=alpha+sum(lam)
            if max(F@new-par.intercept-H*next_alpha)>1e-8*max(1.,np.linalg.norm(new)) or np.any(np.diff(new)>1e-8):continue
            dep=V@np.diag(g.T@lam)@V.T;stress=V@np.diag(new)@V.T
            state=PlasticState(strain,parent.plastic_strain+dep,stress,parent.equivalent_plastic_strain,parent.step+1)
            assert np.linalg.norm(par.elastic.stress(strain-state.plastic_strain)-stress)<1e-7
            assert min(lam)>=0 and max(abs(lam*(f@new-par.intercept-H*next_alpha)))<1e-7
            return state,float(next_alpha),dict(active=count,multipliers=lam.tolist(),complementarity=float(max(abs(lam*(f@new-par.intercept-H*next_alpha)))))
    raise ValueError('No admissible independent hardening return.')


def main():
    par=MCParameters(phi_deg=5,psi_deg=0.)
    strains=[np.diag([v,-.3*v,-1.2*v]) for v in [.0001,.0004,.001,.002,.001,.002]]
    old=PlasticState();reference=PlasticState();alpha=0.;maximum=0.
    for strain in strains:
        old,alpha,_=advance(strain,par,old,alpha,0.)
        reference=integrate(strain,par,reference).state
        error=float(np.linalg.norm(old.stress-reference.stress)/max(1.,np.linalg.norm(reference.stress)))
        maximum=max(maximum,error);assert error<1e-8
    model=read(HERE/'refinement/Case3-corrected-L5/input.json');m=model['regions'][0]['material'];F=.7
    par=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),0.)
    frames=read(HERE/'refinement/Case3-corrected-L5/accepted.json')['frames']
    histories={ratio:[PlasticState() for _ in frames[0]['coupled']['plastic_states']] for ratio in (0.,1e-4,1e-3,1e-2)}
    alphas={r:np.zeros(len(states)) for r,states in histories.items()};rows=[]
    for frame in frames[1:]:
        for ratio,states in histories.items():
            errors=[];active=0
            for i,s in enumerate(frame['coupled']['plastic_states']):
                states[i],alphas[ratio][i],detail=advance(np.array(s['strain']),par,states[i],alphas[ratio][i],ratio*par.E)
                errors.append(float(np.linalg.norm(states[i].stress-np.array(s['stress']))/max(1.,np.linalg.norm(s['stress']))));active+=detail['active']>0
            rows.append(dict(gravity=frame['coupled']['factors'][-1],H_over_E=ratio,maximum_stress_change_on_imposed_path=max(errors),active_points=active,maximum_alpha=float(max(alphas[ratio]))))
    write(OUT/'L2/hardening_material_control.json',dict(status='PASS_MATERIAL_REPLAY',H_zero_regression=maximum,rows=rows,
          definition='k=k0+H*alpha; alpha=sum nonnegative face multipliers; H in kPa',
          scope='Imposed original strains at material points. Hardening BEM equilibrium and Fs are not established.'))


if __name__=='__main__':main()
