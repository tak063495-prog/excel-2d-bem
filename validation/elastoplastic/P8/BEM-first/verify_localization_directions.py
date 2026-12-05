"""One-sided exact-return tests, including repeated principal stresses."""
import argparse
import numpy as np
from threadpoolctl import threadpool_limits
from localization_diagnostics import HERE,OUT,read,write,continuum,acoustic
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate,vector


def rate_sequence(state,par,direction):
    before=state.fingerprint();rates=[];faces=[]
    for h in (1e-7,1e-8,1e-9):
        trial=integrate(state.strain[:2,:2]+h*direction,par,state,'plane_strain')
        rates.append((trial.state.stress-state.stress)/h)
        faces.append(trial.active_faces)
    assert state.fingerprint()==before
    scale=max(1.,par.E*np.linalg.norm(direction))
    return rates,faces,float(np.linalg.norm(rates[-1]-rates[-2])/scale)


def main(case=3):
    folder=HERE/f'refinement/Case{case}-corrected-L5';model=read(folder/'input.json');frames=read(folder/'accepted.json')['frames']
    last=frames[-1];m=model['regions'][0]['material'];F=last['strength_factor']
    par=MCParameters(m['E'],m['nu'],m['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F))),0.)
    rows=[]
    old=frames[-2]['coupled']['plastic_states']
    for i,data in enumerate(last['coupled']['plastic_states']):
        state=PlasticState.from_dict(data);previous=PlasticState.from_dict(old[i])
        trial=integrate(state.strain[:2,:2],par,previous,'plane_strain')
        if not trial.active_faces:continue
        Cp,status=continuum(par,state.stress,trial.active_faces)
        # Actual one-sided rank-one responses remain defined at repeated roots.
        tests=[]
        from localization_diagnostics import scan
        angles=list(np.linspace(0,np.pi,16,endpoint=False))
        if Cp is not None:
            candidate=scan(Cp[np.ix_([0,1,3],[0,1,3])],par.E)
            angles.extend(candidate[k]['angle_radians'] for k in ('minimum_singular_value','minimum_symmetric_eigenvalue'))
        for theta in angles:
            n=np.array([np.cos(theta),np.sin(theta)])
            if Cp is None:polarizations=np.eye(2)
            else:
                Q=acoustic(Cp[np.ix_([0,1,3],[0,1,3])],theta)
                _,_,V=np.linalg.svd(Q)
                _,W=np.linalg.eigh((Q+Q.T)/2);polarizations=[V[-1],W[:,0]]
            for g in polarizations:
                for sign in (-1.,1.):
                    e=sign*(np.outer(g,n)+np.outer(n,g))/2
                    rates,faces,conv=rate_sequence(state,par,e)
                    agreement=None
                    if Cp is not None:
                        full=np.zeros((3,3));full[:2,:2]=e
                        agreement=float(np.linalg.norm(vector(rates[-1])-Cp@vector(full))/par.E)
                    tests.append(dict(theta=float(theta),polarization=(sign*g).tolist(),convergence=conv,
                        frozen_branch_error=agreement,admissible_frozen_branch=agreement is not None and agreement<1e-5,
                        response_traction_over_E=(rates[-1][:2,:2]@n/par.E).tolist(),
                        rank_one_work_over_E=float((sign*g)@(rates[-1][:2,:2]@n)/par.E),active_faces=faces[-1]))
        rows.append(dict(cell=i,status=status,tests=tests))
    # Elastic unloading is tested from a yielding point using a negative loading direction.
    p=MCParameters(phi_deg=30,psi_deg=10)
    state=integrate(np.diag([.002,-.001,-.003]),p).state
    unloading=integrate(state.strain+1e-8*np.diag([-1.,0.,1.]),p,state)
    assert not unloading.active_faces
    manufactured=[]
    angle=.413;R=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,1]])
    direction=np.array([[.8,.19,0],[.19,-.3,.07],[0,.07,-.2]])
    for values,branch in [([.002,.002,-.003],'edge_max'),([.002,-.003,-.003],'edge_min'),([.002,.002,.002],'apex')]:
        original=integrate(np.diag(values),p);assert original.report['branch']==branch
        rotated=integrate(R@np.diag(values)@R.T,p)
        for sign in (-1.,1.):
            rates=[]
            for h in (1e-7,1e-8,1e-9):
                trial=integrate(original.state.strain+sign*h*direction,p,original.state)
                transformed=integrate(rotated.state.strain+sign*h*(R@direction@R.T),p,rotated.state)
                np.testing.assert_allclose(transformed.state.stress,R@trial.state.stress@R.T,rtol=1e-10,atol=1e-9)
                rates.append((trial.state.stress-original.state.stress)/h)
            error=float(np.linalg.norm(rates[-1]-rates[-2])/p.E)
            assert error<1e-5,error
            manufactured.append(dict(branch=branch,sign=sign,rate_difference_over_E=error,rotation=True))
    maximum=max(t['convergence'] for r in rows for t in r['tests'])
    assert maximum<1e-5,maximum
    write(OUT/f'L1/Case{case}_directional_verification.json',dict(status='PASS_FINITE_DIRECTION_TESTS',cells=rows,
        maximum_one_sided_rate_difference_over_E=maximum,elastic_unloading=True,edge_apex_regression=manufactured,
        scope='16 plane normals, both polarities. One-sided return replaces a linear tangent at repeated roots. Finite tests leave untested directions open.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--case',type=int,choices=[1,2,3,4],default=3);args=parser.parse_args()
    with threadpool_limits(1):main(args.case)

