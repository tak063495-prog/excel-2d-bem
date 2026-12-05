"""Change psi alone at fixed accepted states to isolate local negative work."""
import numpy as np
from localization_diagnostics import HERE,OUT,read,write
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate


def main():
    summary=read(OUT/'L1/admissibility_summary.json');rows=[]
    for case in range(1,5):
        folder=HERE/f'refinement/Case{case}-corrected-L5'
        model=read(folder/'input.json');m=model['regions'][0]['material']
        frame=read(folder/'accepted.json')['frames'][-1];F=frame['strength_factor']
        w=summary['worst_by_case'][str(case)]
        state=PlasticState.from_dict(frame['coupled']['plastic_states'][w['cell']])
        phi=float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F)))
        n=np.array([np.cos(w['theta']),np.sin(w['theta'])]);g=np.array(w['polarization'])
        direction=(np.outer(g,n)+np.outer(n,g))/2;controls={}
        for label,psi in [('original',0.),('related',phi)]:
            p=MCParameters(m['E'],m['nu'],m['c']/F,phi,psi);values=[]
            for h in (1e-8,1e-9,1e-10):
                t=integrate(state.strain[:2,:2]+h*direction,p,state,'plane_strain')
                work=float(g@((t.state.stress-state.stress)[:2,:2]@n)/h/p.E)
                values.append(dict(h=h,rank_one_work_over_E=work,report=t.report,multipliers=t.multipliers.tolist()))
            controls[label]=values
        assert controls['original'][-1]['rank_one_work_over_E']<-1e-7
        assert controls['related'][-1]['rank_one_work_over_E']>=-1e-7
        rows.append(dict(case=case,cell=w['cell'],F=F,normal=n.tolist(),polarization=g.tolist(),controls=controls))
    write(OUT/'L1/same_state_flow_control.json',dict(status='PASS_CAUSAL_LOCAL_CONTROL',rows=rows,
        conclusion='Changing only psi to phi at identical accepted states removes the tested negative one-sided rank-one work. Nonassociation causes these local negative indicators.',
        limitation='The unique cause of global BEM stopping and of all independent spatial errors remains open.'))


if __name__=='__main__':main()
