"""P7 polynomial eigenstress actions; conservative whole-cell far fields.

The near action is the certified P2 boundary integral. Far fields use separated
Euler factors through degree two. Local -P and the 2D logarithmic correction
remain explicit. No global displacement/stress source matrix is constructed.
"""
import hashlib,time
import numpy as np
from .source_tree import SourceTargetPlan
from .source_fmm import SourceFMM
from .plastic_support import validate_supports,PolynomialStress
from .plastic_integrals import source_fields,source_displacement,SourceFields


class PlasticFMM:
    def __init__(self,targets,cells,mat,*,degree=0,p=None,leaf=8,theta=.08,
                 displacement_only=False,rtol=1e-10,u_atol=1e-13,stress_atol=1e-8,
                 max_level=6,max_points=5_000_000,cache_mb=128.,memory_mb=512.,target_kind='arbitrary'):
        self.cells=tuple(cells);validate_supports(self.cells);self.mat=mat;self.d=d=mat.dimension
        if not self.cells or any(c.dimension!=d for c in self.cells):raise ValueError('Nonempty matching plastic supports required.')
        if not isinstance(degree,int) or isinstance(degree,bool) or not 0<=degree<=2:raise ValueError('Plastic FMM degree must be 0..2.')
        if (not np.isfinite([rtol,u_atol,stress_atol]).all() or not 0<rtol<1 or min(u_atol,stress_atol)<=0
                or not isinstance(max_level,int) or isinstance(max_level,bool) or not 2<=max_level<=6
                or not isinstance(max_points,int) or isinstance(max_points,bool) or max_points<1
                or not isinstance(displacement_only,bool)):
            raise ValueError('Invalid plastic FMM quadrature/mode controls.')
        self.degree=degree;self.displacement_only=displacement_only
        self.targets=np.array(targets,float,copy=True)
        bounds=np.array([[c.vertices.min(axis=0),c.vertices.max(axis=0)] for c in self.cells])
        self.plan=SourceTargetPlan(targets,np.array([c.center for c in self.cells]),bounds,leaf=leaf,theta=theta)
        geometry=hashlib.sha256()
        for cell in self.cells:
            geometry.update(np.asarray(cell.vertices.shape,dtype=np.int64).tobytes())
            geometry.update((cell.vertices-self.plan.origin).tobytes())
        self.engine=SourceFMM(self.plan,mat,p=p if p is not None else (8 if d==2 else 6),
                              mode='displacement' if displacement_only else 'both',
                              cache_mb=cache_mb,memory_mb=memory_mb,degree=degree,
                              source_kind='closed_polynomial_eigenstress',target_kind=target_kind,
                              accuracy_tag=f'{geometry.hexdigest()}:{float(rtol).hex()}:{float(u_atol).hex()}:{float(stress_atol).hex()}:{max_level}')
        self.C=1 if degree==0 else 1+d if degree==1 else 1+d+d*d
        self.channels=self.C if degree==0 or displacement_only else 2*self.C
        self.rtol=rtol;self.u_atol=u_atol;self.stress_atol=stress_atol
        self.max_level=max_level;self.max_points=max_points;self.report={}

    def _weights(self,y,n,P,q,D,gradient=False):
        d=self.d;C=self.C;rn=np.einsum('qi,qi->q',y,n)
        A=q[None]+y@D.T*(.5 if gradient else 1/3)
        if not gradient:A-=q[None]/2
        B=D*(.5 if gradient else 1/6)
        W=np.zeros((len(y),C,d));W[:,0]=np.einsum('qij,qj->qi',P,n)-rn[:,None]*A
        if self.degree:
            W[:,1:1+d]=n[:,:,None]*A[:,None,:]-rn[:,None,None]*B.T[None]
        if self.degree==2:W[:,1+d:]=(n[:,:,None,None]*B.T[None,None,:,:]).reshape(len(y),d*d,d)
        return W

    def _correction(self,cell,p):
        d=self.d
        if d!=2 or self.degree==0:return np.zeros(d),np.zeros((d,d))
        # Exact polygon volume centroid in a small local frame. Vertex means
        # are incorrect for general quadrilaterals and would corrupt m2 terms.
        z=cell.vertices-cell.vertices[0];zz=np.roll(z,-1,axis=0)
        cross=z[:,0]*zz[:,1]-z[:,1]*zz[:,0]
        centroid=(np.sum((z+zz)*cross[:,None],axis=0)/(3*np.sum(cross))
                  +(cell.vertices[0]-self.plan.origin))
        q=p.divergence(np.zeros((1,d)),self.plan.origin)[0]
        D=np.column_stack([p.divergence(np.zeros((1,d)),self.plan.origin,j)[0] for j in range(d)])
        nu=self.mat.effective_nu;a=(3-4*nu)/(8*np.pi*self.mat.mu*(1-nu))
        return -a*cell.measure*(q/2+D@centroid/3),-a*cell.measure*D/6

    def _moments(self,polynomials):
        cheb=self.engine.cheb;d=self.d;moments={};max_change=0.;points=0
        # Straight support faces only; tensor interpolation, Pn degree<=2,
        # and Duffy's additional degree are integrated with spare Gauss order.
        initial=max(12,(d*(cheb.p-1)+2+(2 if d==3 else 1)+1)//2)
        for node in self.plan.source_leaves:
            value=np.zeros((cheb.q,self.channels,d))
            for index in node.ids:
                cell=self.cells[index];poly=polynomials[index];mesh=cell.mesh.recentered()
                q=poly.divergence(np.zeros((1,d)),self.plan.origin)[0]
                D=np.column_stack([poly.divergence(np.zeros((1,d)),self.plan.origin,j)[0] for j in range(d)])
                previous=None;consecutive=0
                for extra in (0,2,4,6,8):
                    trial=np.zeros_like(value);s,w=mesh.regular_rule(initial+extra)
                    for e in range(mesh.ne):
                        points+=len(w)
                        if points>self.max_points:raise RuntimeError('Plastic FMM moment quadrature budget exceeded.')
                        y,j,n=mesh.geometry(e,s);y=y+(cell.vertices[0]-self.plan.origin)
                        P=poly.evaluate(y,self.plan.origin)[:,:d,:d]
                        W=self._weights(y,n,P,q,D)
                        if self.channels!=self.C:W=np.concatenate([W,self._weights(y,n,P,q,D,True)],axis=1)
                        B=cheb.basis(y,node.center,node.half)
                        trial+=np.einsum('qk,qcj,q->kcj',B,W,w*j)
                    if previous is not None:
                        change=float(np.linalg.norm(trial-previous))
                        consecutive=consecutive+1 if change<=1e-14+1e-12*np.linalg.norm(trial) else 0
                        if consecutive>=2:max_change=max(max_change,change);break
                    previous=trial
                else:raise RuntimeError(f'Plastic FMM source moment quadrature unmet at cell {index}.')
                value+=trial
            moments[node.number]=value
        return moments,max_change,points

    def evaluate(self,polynomials):
        start=time.perf_counter();d=self.d;polynomials=tuple(polynomials)
        if len(polynomials)!=len(self.cells) or any(not isinstance(p,PolynomialStress) or p.degree>self.degree for p in polynomials):
            raise ValueError('One matching polynomial per support, within configured degree, required.')
        effective=tuple(p.effective(self.mat) for p in polynomials)
        moments,change,points=self._moments(effective)
        far=self.engine.far(moments,self.channels)
        x=self.plan.targets;factors=np.ones((len(x),self.C))
        if self.degree:factors[:,1:1+d]=x
        if self.degree==2:factors[:,1+d:]=(x[:,:,None]*x[:,None,:]).reshape(len(x),d*d)
        u=np.einsum('nc,nci->ni',factors,far[:,:self.C,:d])
        grad=np.zeros((len(x),d,d));local=np.zeros((len(x),3,3))
        if not self.displacement_only:
            gradient_channels=far[:,:self.C,d:] if self.degree==0 else far[:,self.C:,d:]
            grad=np.einsum('nc,nci->ni',factors,gradient_channels).reshape(-1,d,d)
        corrections=[self._correction(c,p) for c,p in zip(self.cells,effective)]
        near_points=0;near_reports=[]
        for a,b in self.plan.near:
            for index in b.ids:
                cell=self.cells[index];p=polynomials[index]
                controls=dict(rtol=self.rtol,max_points=self.max_points)
                if self.displacement_only:
                    uu,reports=source_displacement(self.targets[a.ids],cell,p,self.mat,atol=self.u_atol/len(self.cells),**controls)
                else:
                    result=source_fields(self.targets[a.ids],cell,p,self.mat,u_atol=self.u_atol/len(self.cells),
                                         stress_atol=self.stress_atol/len(self.cells),max_level=self.max_level,**controls)
                    uu=result.displacement;reports=result.reports
                    grad[a.ids]+=result.gradient
                    local[a.ids]+=self.mat.stress(result.strain)-result.stress
                near_reports.extend(reports);near_points+=sum(r['evaluations'] for r in reports)
                constant,linear=corrections[index]
                # P2 near evaluation already includes this cell's log term.
                u[a.ids]+=uu-(constant+x[a.ids]@linear.T)
        for constant,linear in corrections:u+=constant+x@linear.T
        strain=(grad+grad.transpose(0,2,1))/2;stress=self.mat.stress(strain)-local
        if not all(np.isfinite(v).all() for v in (u,grad,stress)):raise RuntimeError('Nonfinite plastic FMM action.')
        self.report=dict(quadrature_converged=True,fmm_error_certified=False,
                         independent_direct_comparison_required=True,degree=self.degree,
                         moment_last_change=change,moment_points=points,near_points=near_points,
                         total_seconds=time.perf_counter()-start,local_eigenstress_retained=True,
                         logarithmic_correction_retained=True,**self.engine.stats())
        self.report['scope']='polynomial source action with certified direct near blocks; FMM error requires independent comparison'
        self.report['last_counts']['P2P']=self.plan.stats()['near_pairs']
        return u if self.displacement_only else SourceFields(u,grad,strain,stress,near_reports)
