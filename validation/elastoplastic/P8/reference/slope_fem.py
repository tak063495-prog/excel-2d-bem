"""Validation-only independent P2 triangular static SRM discretization.

No BEM kernels, source cells, boundary operators or strength controller are
used. The already independently validated exact MC material-point integrator
is shared explicitly; this is not an independent constitutive implementation.
"""
from dataclasses import dataclass
import hashlib,json
import numpy as np
from scipy.sparse import coo_matrix,bmat,csr_matrix
from scipy.sparse.linalg import spsolve
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate,commit_trial

@dataclass(frozen=True)
class State:
    u: np.ndarray
    points: tuple
    frames: tuple=()
    signature: str=''
    def __post_init__(self):
        u=np.array(self.u,copy=True);u.setflags(write=False);object.__setattr__(self,'u',u)
    def fingerprint(self):
        h=hashlib.sha256(self.signature.encode());h.update(self.u.tobytes());h.update(np.array(self.frames,float).tobytes())
        for p in self.points:h.update(p.fingerprint().encode())
        return h.hexdigest()


def slope_mesh(h):
    if not np.isfinite(h) or h<=0 or any(abs(x/h-round(x/h))>1e-10 for x in [4.,10.,16.,20.]):raise ValueError('Grid must resolve all fixed slope corners.')
    nodes=[];lookup={};triangles=[]
    def index(p):
        key=tuple(p)
        if key not in lookup:lookup[key]=len(nodes);nodes.append(p)
        return lookup[key]
    def height(x):return 10. if x<=10. else 20.-x if x<16. else 4.
    for i in range(round(20/h)):
        for j in range(round(10/h)):
            a=[i*h,j*h];b=[(i+1)*h,j*h];c=[i*h,(j+1)*h];d=[(i+1)*h,(j+1)*h]
            for tri in [[a,b,c],[b,d,c]]:
                if all(p[1]<=height(p[0])+1e-12 for p in tri):triangles.append([index(p) for p in tri])
    midpoints={};elements=[]
    for a,b,c in triangles:
        ids=[a,b,c]
        for x,y in [(a,b),(b,c),(c,a)]:
            key=tuple(sorted([x,y]))
            if key not in midpoints:midpoints[key]=len(nodes);nodes.append(((np.array(nodes[x])+nodes[y])/2).tolist())
            ids.append(midpoints[key])
        elements.append(ids)
    return np.array(nodes),np.array(elements,int)


class SlopeFEM:
    def __init__(self,material,h=2.):
        self.material=dict(material);self.x,self.elements=slope_mesh(h);self.signature=hashlib.sha256(json.dumps(dict(material=self.material,nodes=self.x.tolist(),elements=self.elements.tolist()),sort_keys=True).encode()).hexdigest();self.n=2*len(self.x);self.dofs=(self.elements[:,:,None]*2+np.arange(2)).reshape(-1,12)
        self.B=[];self.weights=[];self.body=np.zeros(self.n);self.area=0.
        quadrature=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
        for ids,dofs in zip(self.elements,self.dofs):
            p=self.x[ids[:3]];area=abs(np.linalg.det((p[1:]-p[0]).T))/2;grad=np.linalg.inv(np.c_[np.ones(3),p])[1:].T;blocks=[];self.area+=area
            for q in quadrature:
                derivatives=np.vstack([(4*q[i]-1)*grad[i] for i in range(3)]+[4*(q[i]*grad[j]+q[j]*grad[i]) for i,j in [(0,1),(1,2),(2,0)]]);B=np.zeros((3,12));B[0,0::2]=derivatives[:,0];B[1,1::2]=derivatives[:,1];B[2,0::2]=derivatives[:,1];B[2,1::2]=derivatives[:,0];blocks.append(B)
            self.B.append(blocks);self.weights.append([area/3]*3);body=np.zeros(12);body[7::2]=-material['gamma']*area/3;np.add.at(self.body,dofs,body)
        self.B=np.array(self.B);self.weights=np.array(self.weights);self.rows=np.repeat(self.dofs,12,axis=1).ravel();self.columns=np.tile(self.dofs,(1,12)).ravel()
        fixed=[2*i+j for i,p in enumerate(self.x) for j in range(2) if p[1]==0 or (j==0 and p[0] in (0.,20.))];self.free=np.setdiff1d(np.arange(self.n),fixed);self.fixed=np.array(fixed,int);self.scale=max(1.,np.linalg.norm(self.body,ord=1));self.m=3*len(self.elements)
        if abs(self.area-158.)>1e-10 or abs(-sum(self.body[1::2])-material['gamma']*158.)>1e-9:raise ValueError('Independent slope geometry/body load mismatch.')
    def initial(self):return State(np.zeros(self.n),tuple(PlasticState() for _ in range(self.m)),signature=self.signature)
    def parameters(self,F):
        if not np.isfinite(F) or F<=0:raise ValueError('Positive strength factor required.')
        p=self.material;return MCParameters(p['E'],p['nu'],p['c']/F,float(np.rad2deg(np.arctan(np.tan(np.deg2rad(p['phi_deg']))/F))),0.)
    def evaluate(self,u,F,load,parent,jacobian=False):
        if parent.signature!=self.signature or parent.u.shape!=(self.n,) or len(parent.points)!=self.m:raise ValueError('Independent FEM history family mismatch.')
        strain=np.einsum('egij,ej->egi',self.B,u[self.dofs]);parameters=self.parameters(F);trials=[];stress=[];tangents=[]
        for e,old in zip(strain.reshape(-1,3),parent.points):
            trial=integrate([[e[0],e[2]/2],[e[2]/2,e[1]]],parameters,old,'plane_strain');trials.append(trial);s=trial.state.stress;stress.append([s[0,0],s[1,1],s[0,1]])
            if jacobian:tangents.append(trial.tangent*np.array([1.,1.,.5])[None,:])
        stress=np.array(stress).reshape(-1,3,3);local=np.einsum('egij,egi,eg->ej',self.B,stress,self.weights);internal=np.bincount(self.dofs.ravel(),weights=local.ravel(),minlength=self.n);residual=internal-load*self.body
        if not jacobian:return residual,tuple(trials)
        D=np.array(tangents).reshape(-1,3,3,3);Ke=np.einsum('egij,egik,egkl,eg->ejl',self.B,D,self.B,self.weights,optimize=True);K=coo_matrix((Ke.ravel(),(self.rows,self.columns)),shape=(self.n,self.n)).tocsr()
        return residual,tuple(trials),K
    def _accept(self,u,F,load,parent,trials,residual,history):
        if np.max(abs(residual[self.free]))/self.scale>1e-10:raise RuntimeError('Independent FEM free residual gate failed.')
        for old,t in zip(parent.points,trials):commit_trial(old,t)
        candidate=State(u,tuple(t.state for t in trials),parent.frames+((F,load),),self.signature);reaction=np.zeros((len(self.x),2));reaction.ravel()[self.fixed]=residual[self.fixed]
        total=reaction.sum(axis=0)+load*self.body.reshape(-1,2).sum(axis=0);balance=float(np.linalg.norm(total)/max(np.linalg.norm(reaction,axis=1).sum()+np.linalg.norm(load*self.body.reshape(-1,2).sum(axis=0)),1.))
        if balance>1e-7:raise RuntimeError('Independent FEM force balance failed.')
        return candidate,dict(F=float(F),gravity=float(load),residual_history=history,force_balance=balance,maximum_displacement=float(np.max(np.linalg.norm(u.reshape(-1,2),axis=1))),active_points=sum(s.equivalent_plastic_strain>1e-14 for s in candidate.points),classification='EQUILIBRIUM_ONLY; not Fs')
    def trial(self,F,load,parent,maxiter=40):
        before=parent.fingerprint();u=parent.u.copy();history=[]
        for iteration in range(maxiter+1):
            r,tr,K=self.evaluate(u,F,load,parent,True);norm=float(np.max(abs(r[self.free]))/self.scale);history.append(norm)
            if norm<=1e-12:break
            if iteration==maxiter:raise RuntimeError('FEM_NEWTON_UNDETERMINED')
            du=np.zeros(self.n);du[self.free]=spsolve(K[self.free][:,self.free],-r[self.free])
            for cut in range(24):
                v=u+du*2.**(-cut);rr,_=self.evaluate(v,F,load,parent)
                if np.linalg.norm(rr[self.free])<(1-1e-4*2.**(-cut))*np.linalg.norm(r[self.free]):u=v;break
            else:raise RuntimeError('FEM_LINE_SEARCH_UNDETERMINED')
        candidate,report=self._accept(u,F,load,parent,tr,r,history)
        if parent.fingerprint()!=before:raise RuntimeError('Independent FEM parent mutated.')
        return candidate,report
    def control_row(self,point,component=1):
        p=np.asarray(point,float)
        for ids in self.elements:
            q=self.x[ids[:3]];bary=np.r_[1.,p]@np.linalg.inv(np.c_[np.ones(3),q])
            if min(bary)>=-1e-12:
                N=np.r_[bary*(2*bary-1),[4*bary[i]*bary[j] for i,j in [(0,1),(1,2),(2,0)]]];row=np.zeros(self.n);row[2*ids+component]=N
                if np.max(abs(row[self.fixed]))>1e-12:raise ValueError('Independent control includes prescribed DOF.')
                return row
        raise ValueError('Control point outside slope.')

    def displacement_trial(self,parent,row,target,maxiter=60):
        if not parent.frames or parent.frames[-1][1]!=1.:raise ValueError('Complete reference gravity path first.')
        before=parent.fingerprint();u=parent.u.copy();F=float(parent.frames[-1][0])+.001;history=[]
        def evaluate(u,F,jac=False):
            packet=self.evaluate(u,F,1.,parent,jac);r,tr=packet[:2];res=np.r_[r[self.free]/self.scale,(row@u-target)/20.]
            if not jac:return res,r,tr
            h=min(1e-5*max(1.,F),F*.25);plus=self.evaluate(u,F+h,1.,parent)[0];minus=self.evaluate(u,F-h,1.,parent)[0];dF=(plus-minus)/(2*h)
            J=bmat([[packet[2][self.free][:,self.free]/self.scale,csr_matrix(dF[self.free,None]/self.scale)],
                    [csr_matrix(row[None,self.free]/20.),csr_matrix((1,1))]],format='csr')
            return res,r,tr,J
        for iteration in range(maxiter+1):
            res,r,tr,J=evaluate(u,F,True);norm=float(max(abs(res)));history.append(norm)
            if norm<=1e-12:break
            if iteration==maxiter:raise RuntimeError('FEM_BRANCH_NEWTON_UNDETERMINED')
            delta=spsolve(J,-res)
            if not np.isfinite(delta).all():raise RuntimeError('FEM_BRANCH_SINGULAR_UNDETERMINED')
            for cut in range(24):
                step=2.**(-cut);v=u.copy();v[self.free]+=delta[:-1]*step;newF=F+delta[-1]*step
                try:rr,_,_=evaluate(v,newF)
                except (ValueError,RuntimeError):continue
                if np.linalg.norm(rr)<(1-1e-4*step)*np.linalg.norm(res):u=v;F=float(newF);break
            else:raise RuntimeError('FEM_BRANCH_LINE_SEARCH_UNDETERMINED')
        candidate,report=self._accept(u,F,1.,parent,tr,r,history);report['control_displacement']=float(row@u);report['control_target']=float(target)
        if parent.fingerprint()!=before:raise RuntimeError('Independent FEM branch changed parent.')
        if F<=parent.frames[-1][0]:raise TurningCandidate(candidate,report)
        return candidate,report


class TurningCandidate(RuntimeError):
    def __init__(self,candidate,report):
        super().__init__('FEM_CERTIFIED_TURNING_CANDIDATE; not committed; Fs unestablished');self.candidate=candidate;self.report=dict(report,classification='CERTIFIED_TURNING_CANDIDATE; not committed; Fs unestablished')
