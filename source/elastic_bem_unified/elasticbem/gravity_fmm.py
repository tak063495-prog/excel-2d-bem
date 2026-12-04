"""Opt-in P7 constant-gravity action with exclusive surface near/far blocks.

Only the homogeneous Kelvin factors use the hierarchy. The two-dimensional
logarithmic area correction is exact and is added once, after near/far sums.
Quadrature convergence and FMM approximation are deliberately separate reports.
"""
import hashlib,time
import numpy as np
from .source_tree import SourceTargetPlan
from .source_fmm import SourceFMM
from .material import kernels, gradients
from .gravity import measure
from .rules import triangle_self


class GravityFMM:
    def __init__(self, mesh, mat, targets, *, p=None, leaf=16, theta=.35,
                 rtol=1e-10, atol=1e-13, max_level=6,
                 cache_mb=128., memory_mb=512., max_points=5_000_000):
        if mesh.dimension != mat.dimension:
            raise ValueError('Matching gravity mesh/material dimensions required.')
        if (not np.isfinite([rtol, atol]).all() or not 0 < rtol < 1 or atol <= 0
                or not isinstance(max_level, int) or isinstance(max_level, bool)
                or not 2 <= max_level <= 6 or not isinstance(max_points, int)
                or isinstance(max_points, bool) or max_points < 1):
            raise ValueError('Invalid gravity quadrature controls.')
        start=time.perf_counter()
        self.mesh=mesh.recentered(); self.mat=mat; self.d=mat.dimension
        centers=mesh.x.reshape(mesh.ne,mesh.nfield,self.d).mean(axis=1)
        self.plan=SourceTargetPlan(targets,centers,mesh.v[::mesh.nfield],leaf=leaf,theta=theta)
        # Public inputs stay in world coordinates; all kernel/moment arithmetic
        # shares the plan frame without reconstructing large world coordinates.
        self.offset=mesh.vertices[0]-self.plan.origin
        world=np.asarray(targets);self.owned_targets=[]
        if world.shape==mesh.x.shape and np.array_equal(world,mesh.x):
            self.owned_targets=[(i//mesh.nfield,i%mesh.nfield) for i in range(len(world))]
        else:
            lookup={}
            for i,point in enumerate(mesh.x):
                key=tuple(point);lookup[key]=None if key in lookup else (i//mesh.nfield,i%mesh.nfield)
            self.owned_targets=[lookup.get(tuple(point)) for point in world]
        geometry=hashlib.sha256(self.mesh.curves.tobytes()).hexdigest()
        self.engine=SourceFMM(self.plan,mat,p=p if p is not None else (8 if self.d==2 else 6),
                              mode='both',cache_mb=cache_mb,memory_mb=memory_mb,
                              source_kind='constant_gravity_surface',
                              accuracy_tag=f'quadrature:{geometry}:{float(rtol).hex()}:{float(atol).hex()}:{max_level}')
        self.rtol=rtol; self.atol=atol; self.max_level=max_level
        self.max_points=max_points; self.points=0; self.moment_change=0.
        self.near_change=0.; self.near_evaluations=0; self.moments={}
        self.setup_seconds=time.perf_counter()-start
        self.report={}

    def _budget(self, n):
        self.points+=n
        if self.points>self.max_points:
            raise RuntimeError('Gravity FMM quadrature point budget exceeded.')

    def _moments(self):
        d=self.d; ch=d+1; cheb=self.engine.cheb
        # The flux times a tensor Chebyshev polynomial is polynomial in the
        # geometry parameters. Account for curved triangle Jacobian normals
        # and the additional Duffy Jacobian degree, rather than fixing order 12.
        g=2 if self.mesh.order==2 else 1
        degree=d*(cheb.p-1)*g+g+(d-1)*(g-1)
        initial=max(12,(degree+(2 if d==3 else 1)+1)//2)
        for node in self.plan.source_leaves:
            value=np.zeros((cheb.q,ch,d))
            for e in node.ids:
                previous=None; consecutive=0
                for extra in (0,2,4,6,8):
                    s,w=self.mesh.regular_rule(initial+extra)
                    self._budget(len(w)); y,j,n=self.mesh.geometry(e,s); y=y+self.offset
                    B=cheb.basis(y,node.center,node.half)
                    weights=np.c_[np.einsum('qi,qi->q',y,n),-n]
                    trial=(B.T@((w*j)[:,None]*weights))[:,:,None]*self.mat.body_force
                    if previous is not None:
                        change=float(np.linalg.norm(trial-previous))
                        consecutive=consecutive+1 if change<=1e-14+1e-12*np.linalg.norm(trial) else 0
                        if consecutive>=2:
                            self.moment_change=max(self.moment_change,change); break
                    previous=trial
                else: raise RuntimeError(f'Gravity source moment quadrature unmet at panel {e}.')
                value+=trial
            self.moments[node.number]=value

    def _near(self, x, e, known=None):
        # Work in the mesh's small local frame for geometric proximity tests.
        x=x-self.offset; mesh=self.mesh; d=self.d
        matching=known is not None and known[0]==e
        if matching:x=mesh.x[e*mesh.nfield+known[1]]
        normal=mesh.normal[e*mesh.nfield]
        if np.all((mesh.curves[e]-x)@normal==0):
            return np.zeros(d+d*d)
        if matching:param=mesh.param_nodes[known[1]];own=True
        else:
            param,distance=mesh.closest(e,x)
            own=distance<=16*np.finfo(float).eps*mesh.scale
        previous=None; consecutive=0
        for level in range(self.max_level+1):
            order=([12,20,32,48,72,112,128] if d==2 else [6,8,12,16,24,32,48])[level]
            if own and d==3:
                self_order=mesh.self_order+8*level
                if self_order>128: raise RuntimeError('Gravity FMM self quadrature exceeds order 128.')
                s,w=triangle_self(param,self_order)
            else:
                s,w=mesh.integration_rule(e,x,self_param=param if own else None,level=level,order=order)
            self._budget(len(w)); self.near_evaluations+=len(w)
            y,j,n=mesh.geometry(e,s)
            if own and np.any(np.all(y==x,axis=1)):y=mesh.separation(e,s,x,param);target=np.zeros(d)
            else:target=x
            rn=np.einsum('qi,qi->q',y-target,n)
            U=kernels(target[None],y,self.mat,traction=False)[0][0]
            du=gradients(target,y,n,self.mat,traction=False)[0]
            u=.5*np.einsum('q,qij,j->i',w*j*rn,U,self.mat.body_force)
            grad=np.einsum('q,qijl,j->il',w*j*rn,du,self.mat.body_force)
            trial=np.r_[u,grad.ravel()]
            if previous is not None:
                change=np.abs(trial-previous)
                # Per-panel absolute budget also certifies sums whose terms
                # cancel. Displacement and gradient components are separate.
                ok=np.all(change<=self.atol/mesh.ne+self.rtol*np.abs(trial))
                consecutive=consecutive+1 if ok else 0
                if consecutive>=2:
                    self.near_change=max(self.near_change,float(max(change))); return trial
            previous=trial
        raise RuntimeError(f'Gravity FMM near quadrature unmet at panel {e}; change {max(change):g}.')

    def evaluate(self):
        start=time.perf_counter(); d=self.d; self.points=0
        self.near_evaluations=0; self.near_change=0.
        if self.mat.gamma==0:
            self.report=dict(active=False,quadrature_converged=True,fmm_error_certified=False,
                             total_seconds=time.perf_counter()-start,global_dense_matrix=False)
            return np.zeros((len(self.plan.targets),d)),np.zeros((len(self.plan.targets),d,d))
        if not self.moments:self._moments()
        far=self.engine.far(self.moments,channels=d+1)
        factors=np.c_[np.ones(len(far)),self.plan.targets]
        action=np.einsum('nc,nco->no',factors,far)
        action[:,:d]*=.5
        for a,b in self.plan.near:
            for i in a.ids:
                for e in b.ids:action[i]+=self._near(self.plan.targets[i],e,self.owned_targets[i])
        if d==2:
            nu=self.mat.effective_nu
            a=(3-4*nu)/(8*np.pi*self.mat.mu*(1-nu))
            action[:,:d]+=.5*a*measure(self.mesh)*self.mat.body_force
        if not np.isfinite(action).all():raise RuntimeError('Nonfinite gravity FMM action.')
        self.report=dict(active=True,quadrature_converged=True,fmm_error_certified=False,
                         independent_direct_comparison_required=True,
                         moment_last_change=self.moment_change,near_last_change=self.near_change,
                         evaluated_points=self.points,near_points=self.near_evaluations,
                         relative_quadrature_tolerance=self.rtol,absolute_quadrature_tolerance=self.atol,
                         setup_seconds=self.setup_seconds,total_seconds=time.perf_counter()-start,
                         direct_near_pairs=self.plan.stats()['near_pairs'],**self.engine.stats())
        self.report['last_counts']['P2P']=self.plan.stats()['near_pairs']
        self.report['scope']='full gravity action: far hierarchy, disjoint direct near blocks and exact 2D log correction'
        return action[:,:d],action[:,d:].reshape(-1,d,d)
