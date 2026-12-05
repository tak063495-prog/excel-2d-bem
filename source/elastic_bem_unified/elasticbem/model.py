"""Shared ND multi-region fully bonded solve. No half-space branch."""
import re,time
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres
from .meshes import Mesh
from .material import Material
from .operators import choose_operator,available_memory
from .gravity import boundary_rhs

def rigid_matrix(x,d):
    if d==2: return np.array([[1.,0.,-x[1]],[0.,1.,x[0]]])
    skew=np.array([[0.,-x[2],x[1]],[x[2],0.,-x[0]],[-x[1],x[0],0.]])
    return np.c_[np.eye(3),-skew]

def build(model):
    d=model.get('dimension')
    if d not in (2,3): raise ValueError('Specify dimension: 2 or 3.')
    if d==3 and 'state' in model and model['state']!='three_dimensional': raise ValueError('3D state is three_dimensional; plane states apply only to 2D.')
    if not isinstance(model.get('regions'),list) or not model['regions']: raise ValueError('At least one finite region required.')
    names={}; regions=[]; settings=dict(model.get('solver',{}))
    for spec in model['regions']:
        if spec.get('kind','finite')!='finite' or 'reference_x' in spec: raise ValueError('Only closed finite regions are supported; infinite-boundary input has been removed.')
        name=spec['name']
        if not isinstance(name,str) or not re.fullmatch(r'[A-Za-z0-9_-]+',name) or name in names: raise ValueError('Unique ASCII region name required.')
        order=spec.get('element_order',model.get('element_order',2)); mesh=Mesh(spec['vertices'],spec['elements'],d,order,model.get('integration')); k=mesh.nfield
        material=spec['material']
        if material.get('model','elastic')!='elastic': raise ValueError('Only the elastic material model is implemented at P1.')
        mat=Material(material['E'],material['nu'],d,model.get('state','plane_strain'),material.get('log_reference',mesh.scale),material.get('gamma',0.),model.get('gravity_direction'))
        mask=np.zeros_like(mesh.x,bool); values=np.zeros_like(mesh.x); assigned=np.zeros(mesh.ne,bool)
        for bc in spec.get('boundary_conditions',[]):
            ee=np.asarray(bc['elements'])
            if ee.ndim!=1 or not np.issubdtype(ee.dtype,np.integer) or np.any(ee<0) or np.any(ee>=mesh.ne) or np.any(assigned[ee]) or len(set(ee.tolist()))!=len(ee): raise ValueError('Invalid/duplicate BC element indices.')
            assigned[ee]=True; kinds=bc['type']; vv=np.asarray(bc['values'],float)
            if len(kinds)!=d or any(v not in ('u','t') for v in kinds) or vv.shape not in ((d,),(k,d)) or not np.isfinite(vv).all(): raise ValueError('BC type/values must match dimension and field node count.')
            for e in ee: mask[k*e:k*(e+1)]=np.array(kinds)=='u'; values[k*e:k*(e+1)]=vv
        names[name]=len(regions); regions.append(dict(name=name,mesh=mesh,mat=mat,mask=mask,values=values,spec=spec,assigned=assigned))
    pairs=[]; paired=set(); graph=[set() for _ in regions]
    for interface in model.get('interfaces',[]):
        aidx=names[interface['region_a']]; bidx=names[interface['region_b']]
        if aidx==bidx: raise ValueError('Interface requires two different regions.')
        a=regions[aidx]; b=regions[bidx]; ma=a['mesh']; mb=b['mesh']; graph[aidx].add(bidx); graph[bidx].add(aidx)
        if ma.order!=mb.order: raise ValueError('Interface field orders and geometry must conform.')
        ea=interface['elements_a']; eb=interface['elements_b']; tol=1e-9*max(ma.scale,mb.scale); k=ma.nfield
        if not ea or len(ea)!=len(eb): raise ValueError('Matching interface element counts required.')
        for e,f in zip(ea,eb):
            if not isinstance(e,int) or not isinstance(f,int) or not 0<=e<ma.ne or not 0<=f<mb.ne: raise ValueError('Invalid interface element.')
            if a['assigned'][e] or b['assigned'][f]: raise ValueError('Do not prescribe exterior BC on an interface.')
            ca=ma.curves[e]; cb=mb.curves[f]
            if d==2:
                geom_good=min(np.max(abs(ca-cb)),np.max(abs(ca-cb[::-1])))<=tol
            else:
                geom_good=np.max(np.min(np.linalg.norm(ca[:,None]-cb[None],axis=-1),axis=1))<=tol and np.max(np.min(np.linalg.norm(ca[:3,None]-cb[None,:3],axis=-1),axis=1))<=tol
            if not geom_good: raise ValueError('Interface geometry including midside nodes must match.')
            for i in range(k*e,k*(e+1)):
                j=k*f+int(np.argmin(np.linalg.norm(mb.x[k*f:k*(f+1)]-ma.x[i],axis=1)))
                if np.linalg.norm(ma.x[i]-mb.x[j])>tol or np.linalg.norm(ma.normal[i]+mb.normal[j])>1e-8: raise ValueError('Interface field points and opposite normals must match.')
                if (aidx,i) in paired or (bidx,j) in paired: raise ValueError('Multiply assigned interface field node.')
                paired.update([(aidx,i),(bidx,j)]); pairs.append((aidx,i,bidx,j))
    seen=set()
    for root in range(len(regions)):
        if root in seen: continue
        component={root}; todo=[root]
        while todo:
            for k in graph[todo.pop()]:
                if k not in component: component.add(k); todo.append(k)
        seen|=component; xyz=np.concatenate([regions[k]['mesh'].x for k in component]); center=xyz.mean(axis=0); scale=max(np.ptp(xyz,axis=0).max(),1e-20); constraints=[]
        for k in component:
            r=regions[k]
            for i,j in np.argwhere(r['mask']): constraints.append(rigid_matrix((r['mesh'].x[i]-center)/scale,d)[j])
        count=3 if d==2 else 6
        if len(constraints)<count or np.linalg.matrix_rank(constraints)<count: raise ValueError(f'Connected component has unresolved {count} rigid-body modes.')
    configured_budget=settings.pop('memory_mb',None)
    if configured_budget is not None and (not np.isfinite(configured_budget) or configured_budget<=0): raise ValueError('Positive finite model memory budget required.')
    total_budget=min(.6*available_memory()/1024**2,configured_budget if configured_budget is not None else float('inf')); remaining=total_budget
    for r in regions:
        r['op'],r['selection']=choose_operator(r['mesh'],r['mat'],memory_mb=remaining,**settings); remaining-=r['selection'][r['selection']['selected']+'_estimated_MB']; r['selection']['model_memory_budget_MB']=total_budget; r['selection']['remaining_model_memory_budget_MB']=remaining
    return regions,pairs,paired

class BoundaryActions:
    """Fixed elastic boundary map with shared bonded-interface unknowns.

    decode uses metres for displacement unknowns and scaled tractions;
    apply preserves the established H u-G t convention. Only small local
    pseudoinverses are used in pre(), never a global explicit inverse.
    """
    @classmethod
    def from_model(cls,model):
        import copy
        return cls(*build(copy.deepcopy(model)))

    def __init__(self,regions,pairs,paired):
        self.regions=regions;self.pairs=pairs;self.paired=paired
        self.d=regions[0]['mesh'].dimension;d=self.d
        self.offsets=np.r_[0,np.cumsum([d*len(r['mesh'].x) for r in regions])]
        self.n=int(self.offsets[-1]);self.groups=[];cursor=0
        for k,r in enumerate(regions):
            for i in range(len(r['mesh'].x)):
                if (k,i) not in paired:self.groups.append(('external',[(k,i)],cursor,r['mat'].E/r['mesh'].scale));cursor+=d
        for a,i,b,j in pairs:
            scale=np.sqrt(regions[a]['mat'].E*regions[b]['mat'].E)/max(regions[a]['mesh'].scale,regions[b]['mesh'].scale)
            self.groups.append(('interface',[(a,i),(b,j)],cursor,scale));cursor+=2*d
        if cursor!=self.n:raise ValueError('Unknown/equation count mismatch.')
        self.u0=[np.where(r['mask'],r['values'],0.) for r in regions]
        self.t0=[np.where(r['mask'],0.,r['values']) for r in regions]
        for a,i,b,j in pairs:self.u0[a][i]=self.u0[b][j]=0.;self.t0[a][i]=self.t0[b][j]=0.
        self.local_preconditioners=[]
        for kind,nodes,c,scale in self.groups:
            rows=np.concatenate([np.arange(self.offsets[k]+d*i,self.offsets[k]+d*(i+1)) for k,i in nodes])
            if kind=='external':
                k,i=nodes[0];op=regions[k]['op'];B=np.where(regions[k]['mask'][i][None],-op.diagG[i]*scale,op.diagH[i])
            else:
                (a,i),(b,j)=nodes;oa=regions[a]['op'];ob=regions[b]['op']
                B=np.block([[oa.diagH[i],-oa.diagG[i]*scale],[ob.diagH[j],ob.diagG[j]*scale]])
            self.local_preconditioners.append((rows,c,np.linalg.pinv(B,rcond=1e-12)))

        # Compile the fixed gather/scatter layout once for Krylov matvecs.
        u_indices=[np.zeros(v.shape,dtype=np.intp) for v in self.u0]
        t_indices=[np.zeros_like(v) for v in u_indices]
        u_scales=[np.zeros_like(v) for v in self.u0]
        t_scales=[np.zeros_like(v) for v in self.t0]
        for kind,nodes,c,scale in self.groups:
            components=np.arange(c,c+d)
            if kind=='external':
                k,i=nodes[0]; mask=regions[k]['mask'][i]
                u_indices[k][i]=t_indices[k][i]=components
                u_scales[k][i]=~mask
                t_scales[k][i]=np.where(mask,scale,0.)
            else:
                (a,i),(b,j)=nodes
                u_indices[a][i]=u_indices[b][j]=components
                t_indices[a][i]=t_indices[b][j]=components+d
                u_scales[a][i]=u_scales[b][j]=1.
                t_scales[a][i]=scale
                t_scales[b][j]=-scale
        self._displacement_layout=list(zip(u_indices,u_scales))
        self._traction_layout=list(zip(t_indices,t_scales))
        self._preconditioner_batches=[]
        for width in (d,2*d):
            batch=[(rows,c,inv) for rows,c,inv in self.local_preconditioners if len(rows)==width]
            if batch:
                rows,starts,inverse=map(np.asarray,zip(*batch))
                self._preconditioner_batches.append((rows,starts[:,None]+np.arange(width),inverse))

    def _vector(self,z):
        if np.iscomplexobj(z):raise ValueError('Real finite boundary unknowns required.')
        value=np.asarray(z,float)
        if value.shape not in ((self.n,),(self.n,1)) or not np.isfinite(value).all():
            raise ValueError('Finite boundary vector must match the fixed unknown count.')
        return value.reshape(self.n)

    def decode(self,z):
        z=self._vector(z)
        uu=[z[indices]*scales for indices,scales in self._displacement_layout]
        tt=[z[indices]*scales for indices,scales in self._traction_layout]
        return uu,tt

    def scatter_regional_columns(self, output, rows, region, displacement, traction, scale):
        """Add a regional linear field map in the global boundary coordinates."""
        for matrix,layout in ((displacement,self._displacement_layout),
                              (traction,self._traction_layout)):
            indices,weights=layout[region]
            indices=indices.ravel();weights=weights.ravel()
            active=weights!=0
            # A connected interface uses one occurrence per region, with
            # separate displacement and signed traction coordinates.
            output[np.ix_(rows,indices[active])]+=matrix[:,active]*(scale*weights[active])

    def apply(self,uu,tt):
        uu,tt=list(uu),list(tt)
        if len(uu)!=len(self.regions) or len(tt)!=len(self.regions):raise ValueError('Fields required for every fixed region.')
        for r,u,t in zip(self.regions,uu,tt):
            if np.iscomplexobj(u) or np.iscomplexobj(t) or np.asarray(u).shape!=r['mesh'].x.shape or np.asarray(t).shape!=r['mesh'].x.shape or not np.isfinite(u).all() or not np.isfinite(t).all():
                raise ValueError('Finite real boundary fields must match each fixed mesh.')
        return np.concatenate([r['op'].apply(-t,u).ravel() for r,u,t in zip(self.regions,uu,tt)])

    def matvec(self,z):return self.apply(*self.decode(z))

    def pre(self,v):
        v=self._vector(v)
        out=np.zeros(self.n)
        for rows,columns,inverse in self._preconditioner_batches:
            out[columns]=(inverse@v[rows,None])[...,0]
        return out

    def operator(self):return LinearOperator((self.n,self.n),matvec=self.matvec,dtype=float)

    def preconditioner(self):return LinearOperator((self.n,self.n),matvec=self.pre,dtype=float)


def solve_model(model):
    specifications=model.get('regions')
    if isinstance(specifications,list) and any(spec.get('material',{}).get('model','elastic')=='mohr_coulomb' for spec in specifications if isinstance(spec,dict)):
        from .elastoplastic import solve_elastoplastic
        return solve_elastoplastic(model)
    start=time.perf_counter(); regions,pairs,paired=build(model);d=model['dimension']
    actions=BoundaryActions(regions,pairs,paired);n=actions.n
    u0,t0=actions.u0,actions.t0;decode,apply,pre=actions.decode,actions.apply,actions.pre
    gravity=[boundary_rhs(r['mesh'],r['mat']) for r in regions]
    rhs=np.concatenate([value.ravel() for value,check in gravity])-apply(u0,t0);A=actions.operator()
    config=model.get('linear_solver',{}); rtol=config.get('rtol',1e-9); restart=config.get('restart',100); maxiter=config.get('maxiter',200)
    if not 0<rtol<1 or restart<1 or maxiter<1: raise ValueError('Invalid GMRES controls.')
    history=[]; z,info=gmres(A,rhs,M=LinearOperator((n,n),matvec=pre,dtype=float),rtol=rtol,atol=0,restart=restart,maxiter=maxiter,callback=history.append,callback_type='pr_norm'); residual=np.linalg.norm(A@z-rhs)/max(np.linalg.norm(rhs),1e-300); good=info==0 and residual<=max(2*rtol,1e-12)
    uu,tt=decode(z); uu=[u+v for u,v in zip(uu,u0)]; tt=[t+v for t,v in zip(tt,t0)]
    report=dict(dimension=d,converged=bool(good),error_code='OK' if good else 'LINEAR_SOLVE_TOLERANCE_UNMET',gmres_info=int(info),true_relative_residual=float(residual),iterations=len(history),seconds=time.perf_counter()-start,interface_field_nodes=len(pairs),interface_displacement_jump_max=float(max([np.max(abs(uu[a][i]-uu[b][j])) for a,i,b,j in pairs] or [0.])),interface_traction_imbalance_max=float(max([np.max(abs(tt[a][i]+tt[b][j])) for a,i,b,j in pairs] or [0.])))
    report['gravity']=[dict(region=r['name'],body_force_kN_m3=r['mat'].body_force.tolist(),**check) for r,(value,check) in zip(regions,gravity)]
    return regions,uu,tt,report
