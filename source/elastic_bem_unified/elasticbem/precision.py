"""Shared physical-tolerance Gauss -> DE interior evaluation, retains failures."""
from dataclasses import dataclass,replace
import time,warnings
import numpy as np
from .material import kernels,gradients
from .gravity import integrand as gravity_integrand
from .meshes import geom_line
@dataclass(frozen=True)
class QuadraturePolicy:
    mode: str='auto'
    displacement_tol: float=1e-8
    stress_tol: float=1e-3
    near_ratio: float=.2
    max_de_level: int=6
    max_gauss_level: int=6
    max_points: int=200000
    min_distance_ratio: float=1e-10
    batch_far_2d: bool=False
    def __post_init__(self):
        if not isinstance(self.batch_far_2d,bool):raise ValueError('batch_far_2d must be boolean.')
        if self.mode not in ('auto','gauss','de') or not np.isfinite([self.displacement_tol,self.stress_tol,self.near_ratio,self.min_distance_ratio]).all() or min(self.displacement_tol,self.stress_tol,self.near_ratio,self.min_distance_ratio)<=0 or self.max_points<1 or min(self.max_de_level,self.max_gauss_level)<2: raise ValueError('Invalid quadrature policy.')

def json_safe(v):
    if isinstance(v,dict): return {k:json_safe(a) for k,a in v.items()}
    if isinstance(v,(list,tuple)): return [json_safe(a) for a in v]
    if isinstance(v,np.ndarray): return json_safe(v.tolist())
    if isinstance(v,(float,np.floating)): return float(v) if np.isfinite(v) else None
    if isinstance(v,np.integer): return int(v)
    if isinstance(v,np.bool_): return bool(v)
    return v

def _field_integrand(x,y,n,mat,uy,ty,uref):
    d=mat.dimension
    U,D=kernels(x[None],y,mat); T=np.einsum('qijk,qk->qij',D[0],n)
    uv=np.einsum('qij,qj->qi',U[0],ty)-np.einsum('qij,qj->qi',T,uy-uref)
    dU,dT=gradients(x,y,n,mat)
    grad=np.einsum('qijl,qj->qil',dU,ty)-np.einsum('qijl,qj->qil',dT,uy-uref)
    stress=mat.stress((grad+grad.transpose(0,2,1))/2)
    if mat.gamma:
        body_u,body_grad=gravity_integrand(x,y,n,mat,gradient=True)
        uv+=body_u
        stress+=mat.stress((body_grad+body_grad.transpose(0,2,1))/2)
    f=np.c_[uv,stress[:,:d,:d].reshape(-1,d*d)]
    return np.c_[f,stress[:,2,2]] if d==2 else f


def _regular_cache(mesh,u,t):
    """Reuse geometry and interpolated boundary data only within one fields call."""
    cache=[]
    for order in (8,12,20):
        s,w=mesh.regular_rule(order)
        N=mesh.shape(s)
        y,j,n=map(np.stack,zip(*(mesh.geometry(e,s) for e in range(mesh.ne))))
        cache.append((y,n,j*w,N@u.reshape(mesh.ne,mesh.nfield,2),N@t.reshape(mesh.ne,mesh.nfield,2)))
    return cache


def _straight_query(mesh,x,policy):
    """Project on affine line elements and sum their oriented winding angles."""
    curves=mesh.curves
    first,last=curves[:,0],curves[:,-1]
    mid=(first+last)/2
    if mesh.order==2 and not np.array_equal(mid,curves[:,1]):return None
    b=(last-first)/2
    s=np.clip(-np.einsum('ei,ei->e',b,mid-x)/np.einsum('ei,ei->e',b,b),-1.,1.)
    shape=geom_line(s[:,None],mesh.order)[0]
    foot=first+np.einsum('ea,eai->ei',shape,curves-first[:,None])
    distance=np.linalg.norm(foot-x,axis=1)
    floor=128*np.finfo(float).eps*max(mesh.scale,np.linalg.norm(x))
    nearest=np.partition(distance,1)[:2]
    if nearest.min()<=floor or abs(nearest[0]-nearest[1])<=floor:return None
    if any(np.any(abs(distance-ratio*mesh.element_length)<=floor) for ratio in (policy.near_ratio,policy.min_distance_ratio)):return None
    a,z=first-x,last-x
    angle=np.arctan2(a[:,0]*z[:,1]-a[:,1]*z[:,0],np.einsum('ei,ei->e',a,z))
    valid=bool(abs(angle.sum())>np.pi and np.all(distance>policy.min_distance_ratio*mesh.element_length))
    return list(zip(s[:,None],distance)),valid


def _regular_trials(x,mat,uref,ids,cache,tolerance):
    """Batch the first three regular rules; unresolved elements use the scalar evaluator."""
    result={}
    for offset in range(0,len(ids),64):
        block=ids[offset:offset+64]
        previous=None
        consecutive=np.zeros(len(block),dtype=int)
        for y,n,w,uy,ty in cache:
            f=_field_integrand(x,y[block].reshape(-1,2),n[block].reshape(-1,2),mat,
                               uy[block].reshape(-1,2),ty[block].reshape(-1,2),uref)
            f=f.reshape(len(block),w.shape[1],7)
            weights=w[block,None,:]
            value=(weights@f)[:,0]
            if previous is not None:
                floor=64*np.finfo(float).eps*(abs(weights)@abs(f))[:,0]
                estimate=np.maximum(abs(value-previous),floor)
                consecutive=np.where(np.all(estimate<=tolerance,axis=1),consecutive+1,0)
            previous=value
        for row,e in enumerate(block):
            result[e]=(value[row],estimate[row],int(consecutive[row]))
    return result


def fields(points,mesh,mat,u,t,policy=None):
    policy=policy or QuadraturePolicy(); points=np.asarray(points,float); d=mesh.dimension; k=mesh.nfield
    requested_policy=policy
    sources=tuple((cell,P) for cell,P in getattr(mesh,'plastic_sources',()) if any(np.any(v) for v in P.effective(mat).coefficients.values()))
    if sources:policy=replace(policy,displacement_tol=policy.displacement_tol/2,stress_tol=policy.stress_tol/2)
    if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all(): raise ValueError('Invalid finite interior point array.')
    if np.asarray(u).shape!=mesh.x.shape or np.asarray(t).shape!=mesh.x.shape or not np.isfinite(u).all() or not np.isfinite(t).all(): raise ValueError('Invalid finite boundary fields.')
    world_points=points
    points=points-mesh.vertices[0]; mesh=mesh.recentered()
    outu=[]; outs=[]; reports=[]; ns=d*d+(1 if d==2 else 0); target=np.r_[np.full(d,policy.displacement_tol),np.full(ns,policy.stress_tol)]
    cache=_regular_cache(mesh,np.asarray(u),np.asarray(t)) if policy.batch_far_2d and d==2 and policy.mode!='de' and policy.max_points>=40 else None
    for x,world_point in zip(points,world_points):
        start=time.perf_counter()
        straight=_straight_query(mesh,x,policy) if cache is not None else None
        if straight is None:
            geoms=[mesh.closest(e,x) for e in range(mesh.ne)]
            valid=min(distance/mesh.element_length[e] for e,(st,distance) in enumerate(geoms))>policy.min_distance_ratio and mesh.inside(x)
        else:geoms,valid=straight
        if not valid:
            outu.append(np.full(d,np.nan)); outs.append(np.full((3,3),np.nan)); reports.append(dict(converged=False,error_code='INVALID_INTERIOR_POINT',value_available=False,point=world_point.tolist())); continue
        nearest=int(np.argmin([distance for st,distance in geoms])); uref=mesh.shape(geoms[nearest][0][None])[0]@u[k*nearest:k*(nearest+1)]; total=np.zeros(d+ns); error=np.zeros(d+ns); details=[]; unavailable=False
        regular={}
        if cache is not None:
            ids=np.array([e for e,(_,dist) in enumerate(geoms) if policy.mode=='gauss' or dist/mesh.element_length[e]>=policy.near_ratio],dtype=int)
            regular=_regular_trials(x,mat,uref,ids,cache,target/mesh.ne)
        for e,(st,distance) in enumerate(geoms):
            eta=distance/mesh.element_length[e]; method='de' if policy.mode=='de' or (policy.mode=='auto' and eta<policy.near_ratio) else 'gauss'; count=0; value=None; estimate=None; good=False; switched=False; reason='refinement_limit_or_roundoff'
            if e in regular and regular[e][2]==2:
                value,estimate,_=regular[e]
                total+=value;error+=estimate
                details.append(dict(element=e,method='gauss',converged=True,reason='two_refinements',evaluations=40,gauss_to_de=False,distance_ratio=eta,error_estimate=estimate.tolist()))
                continue
            def evaluate(method,level):
                nonlocal count
                order=([8,12,20,32,48,72,112][min(level,6)] if d==2 else [4,6,8,12,16,24,32][min(level,6)])*2**max(level-6,0)
                upper=order**(d-1) if method=='gauss' else ((16*2**level+1)*2 if d==2 else 3*(16*2**level+1)*12*2**min(level,4))
                if count+upper>policy.max_points: return None,None
                s,w=mesh.integration_rule(e,x,method=method,level=level,order=order)
                if count+len(w)>policy.max_points: return None,None
                y,j,n=mesh.geometry(e,s); N=mesh.shape(s); uy=N@u[k*e:k*(e+1)]; ty=N@t[k*e:k*(e+1)]
                f=_field_integrand(x,y,n,mat,uy,ty,uref)
                weights=w*j; count+=len(w); return weights@f,64*np.finfo(float).eps*(abs(weights)@abs(f))
            for family in ([method,'de'] if method=='gauss' and policy.mode=='auto' else [method]):
                if family!=method: switched=True
                method=family; previous=None; passed=0
                first_level=0
                if method=='gauss' and e in regular:
                    value,estimate,passed=regular[e]
                    previous=value;count=40;first_level=3
                for level in range(first_level,(policy.max_gauss_level if method=='gauss' else policy.max_de_level)+1):
                    v,floor=evaluate(method,level)
                    if v is None: reason='point_budget'; break
                    value=v
                    if previous is not None:
                        estimate=np.maximum(abs(v-previous),floor); passed=passed+1 if np.all(estimate<=target/mesh.ne) else 0
                        if passed>=2: good=True; reason='two_refinements'; break
                    previous=v.copy()
                if good: break
            if value is None: unavailable=True
            else: total+=value
            error+=estimate if estimate is not None else np.full(d+ns,np.inf)
            details.append(dict(element=e,method=method,converged=good,reason=reason,evaluations=count,gauss_to_de=switched,distance_ratio=eta,error_estimate=estimate.tolist() if estimate is not None else None))
        good=not unavailable and all(a['converged'] for a in details) and np.all(error<=target); uv=total[:d]+uref; stress=np.zeros((3,3)); stress[:d,:d]=total[d:d+d*d].reshape(d,d)
        if d==2: stress[2,2]=total[-1]
        if unavailable: uv[:]=np.nan; stress[:]=np.nan
        report=dict(converged=bool(good),error_code='OK' if good else 'QUADRATURE_TOLERANCE_UNMET',value_available=not unavailable,point=world_point.tolist(),error_estimate=error.tolist(),tolerance=target.tolist(),element_reports=details,de_elements=sum(a['method']=='de' for a in details),seconds=time.perf_counter()-start,error_scope='quadrature estimate only; boundary discretization/FMM/algebraic errors excluded'); reports.append(report); outu.append(uv); outs.append(stress)
        if not good: warnings.warn('QUADRATURE_TOLERANCE_UNMET: computed values retained.',RuntimeWarning)
    outu=np.array(outu);outs=np.array(outs)
    if sources:
        from .plastic_fields import augment
        return augment(world_points,mat,outu,outs,reports,sources,requested_policy)
    return outu,outs,reports
