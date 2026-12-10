"""Independent 1D radial weak-form reference on the exact circular annulus.

Linear radial displacement elements with three Gauss points; no BEM kernels,
source supports or analytic cylinder formula in assembly/solution. The exact
MC material-point law is explicitly shared. Plane strain, phi=psi=0 only.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate,commit_trial


class RadialTresca:
    def __init__(self,elements,E=30000.,nu=.3,c=10.,a=1.,b=2.):
        if not isinstance(elements,int) or elements<4 or not 0<a<b:raise ValueError('At least four radial elements and0<a<b required.')
        self.x=np.linspace(a,b,elements+1);self.dofs=np.c_[np.arange(elements),np.arange(1,elements+1)];q,w=np.polynomial.legendre.leggauss(3);self.B=[];self.weights=[];self.points=[]
        for left,right in zip(self.x[:-1],self.x[1:]):
            h=right-left;N=np.c_[(1-q)/2,(1+q)/2];r=left+(1+q)*h/2
            self.B.append(np.stack([np.tile([-1/h,1/h],(3,1)),N/r[:,None]],axis=1));self.weights.append(w*h/2*r*np.pi/2);self.points.extend(r)
        self.B=np.array(self.B);self.weights=np.array(self.weights);self.points=np.array(self.points);self.n=elements+1;self.parameters=MCParameters(E,nu,c,0.,0.);self.a=a
    def initial(self):return np.zeros(self.n),tuple(PlasticState() for _ in self.points)
    def evaluate(self,u,pressure,parent,jacobian=False):
        strain=np.einsum('egij,ej->egi',self.B,u[self.dofs]);trials=[];stress=[];tangent=[]
        for eps,old in zip(strain.reshape(-1,2),parent):
            t=integrate(np.diag([eps[0],eps[1],0.]),self.parameters,old,'three_dimensional');trials.append(t);stress.append(np.diag(t.state.stress)[:2])
            if jacobian:tangent.append(t.tangent[:2,:2])
        stress=np.array(stress).reshape(-1,3,2);force=np.einsum('egij,egi,eg->ej',self.B,stress,self.weights);r=np.bincount(self.dofs.ravel(),weights=force.ravel(),minlength=self.n);r[0]-=pressure*self.a*np.pi/2
        if not jacobian:return r,tuple(trials)
        D=np.array(tangent).reshape(-1,3,2,2);K=np.einsum('egij,egik,egkl,eg->ejl',self.B,D,self.B,self.weights,optimize=True)
        rows=np.repeat(self.dofs,2,axis=1).ravel();columns=np.tile(self.dofs,(1,2)).ravel()
        return r,tuple(trials),coo_matrix((K.ravel(),(rows,columns)),shape=(self.n,self.n)).tocsr()
    def trial(self,pressure,state,maxiter=40):
        old_u,parent=state;before=[s.fingerprint() for s in parent];u=old_u.copy();scale=max(1.,pressure*self.a*np.pi/2);history=[]
        def potential(value,trials):
            # Associated Tresca only: stored elastic energy plus incremental
            # plastic dissipation minus pressure work is a convex potential.
            # The stress is its gradient even at first yield. A residual norm
            # need not decrease along the elastic tangent at that kink.
            local=[.5*np.sum(t.state.stress*(t.state.strain-t.state.plastic_strain))+
                   np.sum(t.state.stress*(t.state.plastic_strain-old.plastic_strain))
                   for old,t in zip(parent,trials)]
            return float(self.weights.ravel()@local-pressure*self.a*np.pi/2*value[0])
        for iteration in range(maxiter+1):
            r,tr,K=self.evaluate(u,pressure,parent,True);norm=float(max(abs(r))/scale);history.append(norm)
            if norm<=1e-12:break
            if iteration==maxiter:raise RuntimeError('Radial Newton undetermined, not collapse.')
            delta=spsolve(K,-r)
            base=potential(u,tr);direction=float(r@delta)
            if not np.isfinite(delta).all() or direction>=0:raise RuntimeError('Radial potential direction undetermined.')
            for cut in range(24):
                step=2.**(-cut);v=u+delta*step;rr,tt=self.evaluate(v,pressure,parent)
                if potential(v,tt)<=base+1e-4*step*direction or np.linalg.norm(rr)<(1-1e-4*step)*np.linalg.norm(r):u=v;break
            else:raise RuntimeError('Radial line search undetermined, not collapse.')
        for old,t in zip(parent,tr):commit_trial(old,t)
        assert before==[s.fingerprint() for s in parent]
        states=tuple(t.state for t in tr);work=float(sum(w*np.sum(s.stress*s.plastic_strain) for w,s in zip(self.weights.ravel(),states)))
        increment=float(sum(w*np.sum(s.stress*(s.plastic_strain-old.plastic_strain)) for w,s,old in zip(self.weights.ravel(),states,parent)))
        return (u,states),dict(pressure=pressure,residual_history=history,plastic_work=work,
                              plastic_dissipation_increment=increment,
                              outer_active_Gauss_radius=max([r for r,s in zip(self.points,states) if s.equivalent_plastic_strain>1e-14] or [self.a]))
    def field_history(self,radii,frames):
        parents=[PlasticState() for _ in radii];u_values=[]
        for u in frames:
            current=[];u_values=[]
            for r,old in zip(radii,parents):
                e=int(np.clip(np.searchsorted(self.x,r)-1,0,len(self.dofs)-1));left,right=self.x[e:e+2];N=np.array([(right-r)/(right-left),(r-left)/(right-left)]);value=float(N@u[e:e+2]);derivative=float((u[e+1]-u[e])/(right-left));t=integrate(np.diag([derivative,value/r,0.]),self.parameters,old,'three_dimensional');current.append(commit_trial(old,t));u_values.append(value)
            parents=current
        return np.array(u_values),np.array([np.diag(s.stress) for s in parents])
