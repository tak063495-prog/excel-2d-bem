"""Read-only, plane-strain acoustic diagnostics for frozen accepted MC histories.

Continuum results are conditional on the increment's active set. Repeated
principal stresses and singular consistency matrices remain undetermined.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate,tensor,vector,PAIRS

HERE=Path(__file__).parent
OUT=HERE/'localization_multiplier'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def digest(p):return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
def write(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')


def elastic_matrix(par):
    return np.column_stack([vector(par.elastic.stress(tensor(e))) for e in np.eye(6)])


def continuum(par,stress,faces):
    """Tensor contractions use physical shear columns and doubled dual shear."""
    C=elastic_matrix(par)
    if not faces:return C,'ELASTIC'
    s,V=np.linalg.eigh(stress);s=s[::-1];V=V[:,::-1]
    if np.min(abs(np.diff(s)))<1e-8*max(1.,np.linalg.norm(s)):
        return None,'REPEATED_PRINCIPAL_STRESS'
    indices=[PAIRS.index(tuple(face)) for face in faces]
    N=np.array([vector(V@np.diag(par.yield_normals[i])@V.T) for i in indices])
    G=np.array([vector(V@np.diag(par.flow_normals[i])@V.T) for i in indices]).T
    dual=N*np.array([1.,1.,1.,2.,2.,2.])
    K=dual@C@G
    if np.linalg.matrix_rank(K,tol=1e-10*par.E)<len(indices):return None,'SINGULAR_CONSISTENCY'
    return C-C@G@np.linalg.solve(K,dual@C),'CONDITIONAL_ACTIVE_SET'


def acoustic(D,theta):
    n=np.array([np.cos(theta),np.sin(theta)])
    Q=np.empty((2,2))
    for k in range(2):
        strain=(np.outer(np.eye(2)[k],n)+np.outer(n,np.eye(2)[k]))/2
        stress=D@np.array([strain[0,0],strain[1,1],strain[0,1]])
        Q[:,k]=np.array([[stress[0],stress[2]],[stress[2],stress[1]]])@n
    return Q


def scan(D,E):
    angles=np.linspace(0,np.pi,181)[:-1]
    def metrics(t):
        Q=acoustic(D,t)/E
        return np.array([np.linalg.det(Q),np.linalg.svd(Q,compute_uv=False)[-1],np.linalg.eigvalsh((Q+Q.T)/2)[0]])
    samples=np.array([metrics(t) for t in angles]);step=np.pi/180
    result={}
    for j,name in enumerate(('determinant','minimum_singular_value','minimum_symmetric_eigenvalue')):
        # Refine every sampled local minimum, including the periodic seam.
        minima=np.flatnonzero((samples[:,j]<=np.roll(samples[:,j],1))&(samples[:,j]<=np.roll(samples[:,j],-1)))
        candidates=[(float(samples[i,j]),float(angles[i])) for i in minima]
        for i in minima:
            q=minimize_scalar(lambda t:metrics(t)[j],bounds=(angles[i]-step,angles[i]+step),method='bounded',options={'xatol':1e-11})
            candidates.append((float(q.fun),float(q.x%np.pi)))
        best=min(candidates or [(float(samples[0,j]),0.)])
        result[name]=dict(value=best[0],angle_radians=best[1])
    result['maximum_determinant']=float(samples[:,0].max())
    result['maximum_eigenvalue_imaginary_part']=float(max(np.max(abs(np.linalg.eigvals(acoustic(D,t)/E).imag)) for t in angles))
    return result


def verify():
    par=MCParameters(phi_deg=30,psi_deg=0)
    C=elastic_matrix(par);ix=[0,1,3];D=C[np.ix_(ix,ix)]
    for theta in np.linspace(0,np.pi,13):
        n=np.array([np.cos(theta),np.sin(theta)])
        np.testing.assert_allclose(acoustic(D,theta),par.elastic.mu*np.eye(2)+(par.elastic.lam+par.elastic.mu)*np.outer(n,n),atol=1e-10)
    errors=[]
    for psi in (0.,30.):
        p=MCParameters(phi_deg=30,psi_deg=psi)
        trial=integrate(np.diag([.002,-.001,-.003]),p)
        assert len(trial.active_faces)==1
        Cp,status=continuum(p,trial.state.stress,trial.active_faces)
        assert status=='CONDITIONAL_ACTIVE_SET'
        loading=np.diag([1.,.3,-.2]);h=1e-8
        predicted=Cp@vector(loading)
        # Infinitesimal loading about the accepted state approaches the rate tangent.
        perturbed=integrate(trial.state.strain+h*loading,p,trial.state)
        error=float(np.linalg.norm(vector(perturbed.state.stress-trial.state.stress)/h-predicted)/np.linalg.norm(predicted))
        assert error<1e-5,error
        errors.append(error)
        a=.381;R=np.array([[np.cos(a),-np.sin(a),0],[np.sin(a),np.cos(a),0],[0,0,1]])
        rotated,_=continuum(p,R@trial.state.stress@R.T,trial.active_faces)
        np.testing.assert_allclose(tensor(rotated@vector(R@loading@R.T)),R@tensor(predicted)@R.T,rtol=1e-10,atol=1e-8)
    _,status=continuum(par,np.zeros((3,3)),((0,2),))
    assert status=='REPEATED_PRINCIPAL_STRESS'
    return dict(status='PASS',elastic_acoustic=True,related_and_nonrelated_rate_difference=errors,rotation=True,repeated_root_guard=True)


def diagnose(folder):
    model=read(folder/'input.json');spec=model['regions'][0];data=read(folder/'accepted.json')
    if 'frames' not in data:data=read(folder/'frames.json')
    assert model['state']=='plane_strain' and len(model['regions'])==1
    if 'strength_factor' not in data['frames'][0]:
        data['frames']=[dict(strength_factor=1.,coupled=f) for f in data['frames']]
    before=digest(folder/'accepted.json');rows=[];ix=[0,1,3]
    for number,(old,new) in enumerate(zip(data['frames'],data['frames'][1:]),1):
        F=new['strength_factor'];m=spec['material']
        p=MCParameters(m['E'],m['nu'],m['c']/F,np.rad2deg(np.arctan(np.tan(np.deg2rad(m['phi_deg']))/F)),m.get('psi_deg',0.))
        cells=[]
        for i,(a,b) in enumerate(zip(old['coupled']['plastic_states'],new['coupled']['plastic_states'])):
            parent=PlasticState.from_dict(a);current=PlasticState.from_dict(b)
            trial=integrate(current.strain[:2,:2],p,parent,'plane_strain')
            np.testing.assert_allclose(trial.state.stress,current.stress,rtol=1e-8,atol=1e-8)
            Cp,status=continuum(p,current.stress,trial.active_faces)
            row=dict(cell=i,active_faces=trial.active_faces,multipliers=trial.multipliers.tolist(),rate_status=status,
                     algorithmic=scan(trial.tangent,p.E) if trial.active_faces else None)
            row['continuum']=scan(Cp[np.ix_(ix,ix)],p.E) if Cp is not None and trial.active_faces else None
            cells.append(row)
        rows.append(dict(step=number,F=F,gravity=new['coupled']['factors'][-1],cells=cells))
    assert before==digest(folder/'accepted.json')
    write(OUT/'L1'/folder.name/'report.json',dict(frames=rows,input_hash=digest(folder/'input.json'),history_hash=before,
          parent_preserved=True,status='DIAGNOSTIC_ONLY',normalization='Q/E, det(Q/E)',direction_grid=180,
          limitations=['Fixed increment active set, loading direction admissibility not established for all rank-one modes.',
                       'Repeated roots and singular active systems remain undetermined.',
                       'Finite direction search does not prove ellipticity or establish Fs.']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--folder',type=Path);args=parser.parse_args()
    with threadpool_limits(1):
        write(OUT/'L1/regression.json',verify())
        if args.folder:diagnose(args.folder)

