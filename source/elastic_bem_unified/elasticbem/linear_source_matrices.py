"""Simultaneous first-degree source columns on straight 2D supports."""
import numpy as np

from .material import gradients,kernels
from .plastic_integrals import source_displacement,source_fields


def linear_source_columns(points,cell,polynomials,mat,gradient):
    """Use regular rules for remote targets and the original P2 rules otherwise."""
    points=np.asarray(points,float)
    polynomials=tuple(polynomials)
    if points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all():
        raise ValueError('Expected finite two-dimensional target points.')
    if mat.dimension!=2 or cell.dimension!=2 or not polynomials or not all(p.degree==1 and p.dimension==2 for p in polynomials):
        raise ValueError('Expected 2D linear polynomial sources.')
    mesh=cell.mesh.recentered()
    origin=cell.vertices[0]
    local=points-origin
    basis=[p.effective(mat) for p in polynomials]
    div=np.stack([p.divergence(np.zeros((1,2)),origin)[0] for p in basis],axis=-1)
    alpha=(3-4*mat.effective_nu)/(8*np.pi*mat.mu*(1-mat.effective_nu))
    value=np.zeros((len(local),2,len(basis)))
    strain=np.zeros((len(local),2,2,len(basis)))
    reports=[None]*len(local)
    far=np.ones(len(local),dtype=bool)
    for a,b in zip(cell.vertices-origin,np.roll(cell.vertices-origin,-1,axis=0)):
        edge=b-a
        foot=a+np.clip((local-a)@edge/(edge@edge),0.,1.)[:,None]*edge
        far&=np.linalg.norm(local-foot,axis=1)>.2*np.linalg.norm(edge)
    rules=[]
    for order in (12,20,32):
        s,w=mesh.regular_rule(order)
        faces=[]
        for e in range(mesh.ne):
            y,j,n=mesh.geometry(e,s)
            traction=np.stack([np.einsum('qij,qj->qi',p.evaluate(y,origin)[:,:2,:2],n) for p in basis],axis=-1)
            faces.append((y,n,w*j,traction))
        rules.append(faces)
    remote=np.flatnonzero(far)
    for start in range(0,len(remote),16):
        ids=remote[start:start+16]
        x=local[ids]
        inside=np.all(x@cell.equations[:,:2].T+cell.equations[:,2]<0,axis=1)
        eigenstress=np.stack([p.evaluate(x,origin) for p in basis],axis=1)*inside[:,None,None,None] if gradient else None
        previous=None
        passed=np.ones(len(ids),dtype=bool)
        for faces in rules:
            u=np.zeros_like(value[ids]);g=np.zeros_like(strain[ids])
            for y,n,weights,traction in faces:
                delta=y[None]-x[:,None]
                h=np.einsum('bqi,qi->bq',delta,n)
                U=kernels(np.zeros((1,2)),delta.reshape(-1,2),mat,traction=False)[0].reshape(len(ids),len(y),2,2)
                density=traction[None]-h[:,:,None,None]*div/2
                u+=np.einsum('q,bqij,bqjk->bik',weights,U,density)-alpha*np.einsum('q,bq,ik->bik',weights,h,div)/4
                if gradient:
                    normals=np.broadcast_to(n,delta.shape).reshape(-1,2)
                    dU=gradients(np.zeros(2),delta.reshape(-1,2),normals,mat,traction=False)[0].reshape(len(ids),len(y),2,2,2)
                    g+=np.einsum('q,bqijl,bqjk->bilk',weights,dU,traction[None]-h[:,:,None,None]*div)
            eps=(g+g.transpose(0,2,1,3))/2
            stress=mat.stress(np.moveaxis(eps,-1,1))-eigenstress if gradient else None
            if previous is not None:
                du=np.linalg.norm(u-previous[0],axis=1)
                passed&=np.all(du<=1e-13+1e-10*np.linalg.norm(u,axis=1),axis=1)
                if gradient:
                    ds=np.linalg.norm(stress-previous[1],axis=(2,3))
                    passed&=np.all(ds<=1e-8+1e-10*np.linalg.norm(stress,axis=(2,3)),axis=1)
            previous=u,stress
        for j in np.flatnonzero(passed):
            i=ids[j];value[i]=u[j];strain[i]=eps[j]
            reports[i]=dict(converged=True,method='linear source regular rules',evaluations=64*mesh.ne,
                            displacement_last_change_m=du[j].tolist(),stress_last_change_kPa=ds[j].tolist() if gradient else None)
    for i,report in enumerate(reports):
        if report is not None:continue
        used=64*mesh.ne if far[i] else 0
        counts=[]
        for j,p in enumerate(polynomials):
            if gradient:
                result=source_fields(points[i:i+1],cell,p,mat,max_points=5000000-used)
                value[i,:,j]=result.displacement[0];strain[i,:,:,j]=result.strain[0]
                check=result.reports[0]
            else:
                displ,checks=source_displacement(points[i:i+1],cell,p,mat,max_level=8,max_points=5000000-used)
                value[i,:,j]=displ[0];check=checks[0]
            counts.append(used+check['evaluations'])
        total=used+sum(count-used for count in counts)
        reports[i]=dict(converged=True,method='linear source scalar fallback',evaluations=total,
                        shared_evaluations=used,per_column_evaluations=counts)
    return value,strain,reports
