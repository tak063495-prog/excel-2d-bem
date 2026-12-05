"""Fixed linear constant-source FMM action for P5 Krylov/Jv solves.

Quadrature is certified on all local tensor basis columns during setup, then
frozen. A matvec never changes quadrature or uses material-state tolerances.
Only explicitly reported direct near blocks are stored, in CSR format.
"""
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator
from .plastic_fmm import PlasticFMM
from .plastic_support import PolynomialStress
from .plastic_matrices import constant_source_matrices
from .constitutive_mc import tensor


class ConstantSourceAction:
    def __init__(self,targets,cells,mat,components,*,strain=False,**controls):
        start=time.perf_counter();self.base=base=PlasticFMM(targets,cells,mat,degree=0,displacement_only=not strain,**controls)
        self.strain=bool(strain);self.components=tuple(components);self.k=len(self.components);d=mat.dimension
        if not self.k or len(set(self.components))!=self.k or any(not isinstance(j,int) or isinstance(j,bool) or not 0<=j<6 for j in self.components):
            raise ValueError('Distinct tensor components 0..5 required.')
        self.d=d;self.indices=[(0,0),(1,1),(0,1)] if d==2 else [(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)]
        self.out=len(self.indices) if strain else d
        self.shape=(len(base.targets)*self.out,len(cells)*self.k)
        basis=np.array([PolynomialStress(cells[0].center,{(0,)*d:mat.E*tensor(np.eye(6)[j])}).effective(mat).coefficients[(0,)*d] for j in self.components])[:,:d,:d]
        self.templates={};q=base.engine.cheb.q;cheb=base.engine.cheb
        self.moment_nodes=base.plan.source_leaves if base.plan.far else ()
        template_bytes=8*q*len(cells)*self.k*d if self.moment_nodes else 0
        if template_bytes+base.engine.base_bytes+3*base.engine.matrix_bytes>base.engine.memory_budget:
            raise MemoryError('Constant-source moment templates exceed the FMM memory budget.')
        self.moment_change=0.;self.quadrature_reports=[];self.moment_points=0
        for node in self.moment_nodes:
            template=np.zeros((q,len(node.ids),self.k,d))
            for c,index in enumerate(node.ids):
                cell=cells[index];mesh=cell.mesh.recentered();previous=None;passed=0
                initial=max(12,(d*(cheb.p-1)+1+(2 if d==3 else 1)+1)//2)
                for extra in (0,2,4,6,8):
                    trial=np.zeros((q,self.k,d));s,w=mesh.regular_rule(initial+extra)
                    for e in range(mesh.ne):
                        self.moment_points+=len(w)
                        if self.moment_points>base.max_points:raise RuntimeError('Constant-source moment quadrature budget exceeded.')
                        y,j,n=mesh.geometry(e,s);y=y+(cell.vertices[0]-base.plan.origin)
                        B=cheb.basis(y,node.center,node.half);traction=np.einsum('kij,nj->nki',basis,n)
                        trial+=np.einsum('nq,nki,n->qki',B,traction,w*j)
                    if previous is not None:
                        change=float(np.linalg.norm(trial-previous));passed=passed+1 if change<=1e-14+1e-12*np.linalg.norm(trial) else 0
                        if passed>=2:self.moment_change=max(self.moment_change,change);break
                    previous=trial
                else:raise RuntimeError('Constant-source moment basis quadrature unmet.')
                template[:,c]=trial
            self.templates[node.number]=template
        rows=[];cols=[];data=[];near_bytes=0
        for a,b in base.plan.near:
            for index in b.ids:
                uu,ee,reports=constant_source_matrices(base.targets[a.ids],cells[index],mat,self.components,gradient=strain,
                    rtol=base.rtol,u_atol=base.u_atol/len(cells),stress_atol=base.stress_atol/len(cells),max_points=base.max_points)
                values=np.array([ee[:,i,j,:] for i,j in self.indices]).transpose(1,0,2) if strain else uu
                rr=np.broadcast_to((a.ids[:,None,None]*self.out+np.arange(self.out)[None,:,None]),values.shape)
                cc=np.broadcast_to(index*self.k+np.arange(self.k)[None,None,:],values.shape)
                near_bytes+=values.size*24
                # Include construction triplets, final sparse storage, templates,
                # and hierarchy in the explicit allocation guard.
                if template_bytes+3*near_bytes+base.engine.base_bytes+3*base.engine.matrix_bytes>base.engine.memory_budget:
                    raise MemoryError('Constant-source direct near blocks exceed the FMM memory budget.')
                rows.append(rr.ravel());cols.append(cc.ravel());data.append(values.ravel())
                self.quadrature_reports.extend(reports)
        if data:
            self.near=coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=self.shape).tocsr()
        else:self.near=coo_matrix(self.shape).tocsr()
        self.resident_bytes=template_bytes+self.near.data.nbytes+self.near.indices.nbytes+self.near.indptr.nbytes
        # Reserve caller-owned resident maps from the engine's workspace/cache
        # budget, so each matvec cannot silently spend that memory a second time.
        base.engine.memory_budget-=self.resident_bytes
        base.engine.far({})  # Validate fixed workspace before accepting load history.
        self.setup_seconds=time.perf_counter()-start;self.calls=0;self.seconds=0.

    def matvec(self,v):
        if np.iscomplexobj(v):raise ValueError('Real constant-source vector required.')
        v=np.asarray(v,float)
        if v.shape not in ((self.shape[1],),(self.shape[1],1)) or not np.isfinite(v).all():raise ValueError('Finite constant-source vector matching supports required.')
        v=v.reshape(self.shape[1])
        start=time.perf_counter();base=self.base;weights=v.reshape(len(base.cells),self.k)
        moments={node.number:np.einsum('qnkj,nk->qj',self.templates[node.number],weights[node.ids])[:,None,:] for node in self.moment_nodes}
        far=base.engine.far(moments)[:,0]
        if self.strain:
            grad=far[:,self.d:].reshape(-1,self.d,self.d);strain=(grad+grad.transpose(0,2,1))/2
            out=np.array([strain[:,i,j] for i,j in self.indices]).T.ravel()
        else:out=far.ravel()
        out+=self.near@v
        if not np.isfinite(out).all():raise RuntimeError('Nonfinite constant-source action.')
        self.calls+=1;self.seconds+=time.perf_counter()-start
        return out

    def operator(self):return LinearOperator(self.shape,matvec=self.matvec,dtype=float)

    def stats(self):
        stats=self.base.engine.stats();stats['last_counts']=dict(stats['last_counts'],P2P=self.base.plan.stats()['near_pairs'])
        stats['scope']='fixed constant-source action with explicitly stored direct near blocks'
        return dict(**stats,fixed_linear_quadrature=True,setup_seconds=self.setup_seconds,
                    near_entries=int(self.near.nnz),near_density=float(self.near.nnz/np.prod(self.shape)),
                    direct_near_storage_MB=float((self.near.data.nbytes+self.near.indices.nbytes+self.near.indptr.nbytes)/1024**2),
                    moment_templates_MB=sum(v.nbytes for v in self.templates.values())/1024**2,
                    moment_last_change=self.moment_change,moment_points=self.moment_points,calls=self.calls,matvec_seconds=self.seconds)
