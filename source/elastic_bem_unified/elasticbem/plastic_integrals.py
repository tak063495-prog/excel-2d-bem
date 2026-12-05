"""P2 surface-only eigenstress displacement, strain and stress sources.

Integration by parts avoids differentiating a strongly singular volume kernel:
  Q u = integral_dK U (P n) - integral_K U div(P).
The remaining weak volume potentials (constant/linear div P) are converted to
the closed cell boundary by Euler homogeneity, with the 2D log correction.
Target differentiation then uses weak potentials; inside stress includes -P.
"""
from dataclasses import dataclass
import numpy as np
from .material import kernels, gradients
from .plastic_support import validate_supports
from .rules import gauss01, triangle_polar


def _weak_face_rule(st,angular_order):
    """Planar self-face: radial r cancels Kelvin 1/r exactly.

    After cancellation a degree<=2 eigenstress leaves a radial polynomial of
    degree<=2. Three Gauss points integrate it exactly; refine the angular
    direction independently, including collocation near an edge.
    """
    a,wa=gauss01(3);b,wb=gauss01(angular_order);points=[];weights=[]
    vertices=np.array([[0.,0.],[1.,0.],[0.,1.]])
    for x,y in zip(vertices,np.roll(vertices,-1,axis=0)):
        p=x-st;q=y-st;det=abs(p[0]*q[1]-p[1]*q[0])
        if det==0:continue
        direction=(1-b[:,None])*p+b[:,None]*q
        points.append((st+a[:,None,None]*direction[None]).reshape(-1,2))
        weights.append((a[:,None]*wa[:,None]*wb[None]*det).ravel())
    return np.concatenate(points),np.concatenate(weights)


@dataclass
class SourceFields:
    displacement: np.ndarray
    gradient: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    reports: list


def _integrands(x,y,n,p,mat,origin,q0,qjac,gradient=True):
    d=mat.dimension; rn=np.einsum('qi,qi->q',y-x,n)
    U,_=kernels(x[None],y,mat,traction=False); U=U[0]
    P=p.evaluate(y,origin)[:,:d,:d]; traction=np.einsum('qij,qj->qi',P,n)
    q1=(y-x)@qjac.T
    volume_u=rn[:,None]*(np.einsum('qij,j->qi',U,q0)/2+np.einsum('qij,qj->qi',U,q1)/3)
    if d==2:
        a=(3-4*mat.effective_nu)/(8*np.pi*mat.mu*(1-mat.effective_nu))
        volume_u+=a*rn[:,None]*(q0/4+q1/9)
    displacement=np.einsum('qij,qj->qi',U,traction)-volume_u
    if not gradient: return displacement
    dU,_=gradients(x,y,n,mat,traction=False)
    volume_grad=rn[:,None,None]*(np.einsum('qijl,j->qil',dU,q0)+.5*np.einsum('qijl,qj->qil',dU,q1))
    return displacement,np.einsum('qijl,qj->qil',dU,traction)-volume_grad


def source_displacement(points,cell,polynomial,mat,rtol=1e-10,atol=1e-13,max_points=5000000,extended_gauss_3d=False):
    """Continuous displacement source, including cell faces/edges/corners.

    This weak single-layer evaluation is also the boundary load Q used by a
    subsequent coupled solve. A face stress still requires a specified side.
    """
    points=np.asarray(points,float);d=mat.dimension
    if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all() or cell.dimension!=d:
        raise ValueError('Finite points matching source/material dimension required.')
    if not np.isfinite([rtol,atol]).all() or not 0<rtol<1 or atol<=0 or not isinstance(max_points,(int,np.integer)) or isinstance(max_points,(bool,np.bool_)) or max_points<1:
        raise ValueError('Invalid plastic displacement quadrature controls.')
    p=polynomial.effective(mat);mesh=cell.mesh.recentered();origin=cell.vertices[0]
    results=[];reports=[]
    for world in points:
        x=world-origin;closest=[mesh.closest(e,x) for e in range(mesh.ne)]
        q0=p.divergence(x[None],origin)[0]
        qjac=np.column_stack([p.divergence(x[None],origin,j)[0] for j in range(d)])
        previous=None;consecutive=0;count=0
        orders = [12,20,32,48,72,112,128] if d==2 else [6,8,12,16,24,32,48]
        face_orders = [32,48,80,128,192,256,384]
        if d == 3 and extended_gauss_3d:
            orders += [64,80]
            face_orders += [448,512]
        for level, order in enumerate(orders):
            total=np.zeros(d)
            for e,(st,distance) in enumerate(closest):
                on_face=distance<=cell.scale*1e-10
                if on_face and d==3: s,w=_weak_face_rule(st,face_orders[level])
                elif extended_gauss_3d and d == 3 and distance <= .2*mesh.element_length[e]:
                    speed = np.linalg.norm(mesh.derivatives(e,st[None])[0],ord=2)
                    s,w = triangle_polar(st,distance/speed,0,method="asinh",gauss_order=order)
                else: s,w=mesh.integration_rule(e,x,self_param=st if on_face else None,level=level,order=order)
                keep=w>0;s=s[keep];w=w[keep]  # collapsed fans at an exact corner
                count+=len(w)
                if count>max_points: raise RuntimeError('Plastic displacement quadrature point budget exceeded.')
                for begin in range(0,len(w),16384):
                    y,j,n=mesh.geometry(e,s[begin:begin+16384])
                    total+=(w[begin:begin+16384]*j)@_integrands(x,y,n,p,mat,origin,q0,qjac,False)
            if previous is not None:
                error=float(np.linalg.norm(total-previous))
                consecutive=consecutive+1 if error<=atol+rtol*np.linalg.norm(total) else 0
                if consecutive>=2: break
            previous=total.copy()
        else: raise RuntimeError(f'Plastic displacement quadrature tolerance unmet at {world.tolist()}: last change {error:.6g}, target {atol+rtol*np.linalg.norm(total):.6g}.')
        results.append(total);reports.append(dict(point=world.tolist(),converged=True,evaluations=count,last_change_m=error))
    return np.asarray(results).reshape(-1,d),reports


def source_fields(points,cell,polynomial,mat,rtol=1e-10,u_atol=1e-13,stress_atol=1e-8,
                  max_level=6,max_points=5000000,extended_gauss_3d=False):
    points=np.asarray(points,float); d=mat.dimension
    if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all() or cell.dimension!=d:
        raise ValueError('Finite source evaluation points must match support/material dimension.')
    if not np.isfinite([rtol,u_atol,stress_atol]).all() or not 0<rtol<1 or min(u_atol,stress_atol)<=0 or not isinstance(max_level,int) or not 2<=max_level<=6 or not isinstance(max_points,(int,np.integer)) or isinstance(max_points,(bool,np.bool_)) or max_points<1:
        raise ValueError('Invalid plastic-source quadrature controls.')
    p=polynomial.effective(mat); mesh=cell.mesh.recentered(); origin=cell.vertices[0]
    uu=[]; gg=[]; ss=[]; reports=[]
    for world in points:
        x=world-origin
        nearest=min(mesh.closest(e,x)[1] for e in range(mesh.ne))
        if nearest<=cell.scale*1e-10:
            raise ValueError('Support-face stress has distinct side limits; specify an interior or exterior offset.')
        inside=mesh.inside(x)
        local=p.evaluate(x[None],origin)[0] if inside else np.zeros((3,3))
        q0=p.divergence(x[None],origin)[0]
        qjac=np.column_stack([p.divergence(x[None],origin,j)[0] for j in range(d)])
        previous=None; consecutive=0; count=0
        orders = ([12,20,32,48,72,112,128] if d==2 else [6,8,12,16,24,32,48])[:max_level+1]
        rules = [('auto', level, order) for level, order in enumerate(orders)]
        if extended_gauss_3d and d == 3:
            if nearest > .03 * cell.scale:
                rules = [('gauss', 0, order) for order in (12, 20, 32, 48, 64, 80)] + rules
            rules.extend(('gauss', 0, order) for order in (64, 80, 96, 128))
        last_method = None
        for method, level, order in rules:
            if method != last_method:
                previous = None
                consecutive = 0
                last_method = method
            uv=np.zeros(d); grad=np.zeros((d,d))
            for e in range(mesh.ne):
                s,w=mesh.integration_rule(e,x,method=method,level=level,order=order)
                count+=len(w)
                if count>max_points: raise RuntimeError('Plastic source quadrature point budget exceeded; no certified result.')
                # Keep kernel tensors bounded even when near-face DE needs
                # millions of points to complete two refinements.
                for begin in range(0,len(w),16384):
                    z=s[begin:begin+16384]; weights=w[begin:begin+16384]
                    y,j,n=mesh.geometry(e,z)
                    value,derivative=_integrands(x,y,n,p,mat,origin,q0,qjac)
                    uv+=(weights*j)@value
                    grad+=np.einsum('q,qij->ij',weights*j,derivative)
            stress=mat.stress((grad+grad.T)/2)-local
            if previous is not None:
                du=float(np.linalg.norm(uv-previous[0])); ds=float(np.linalg.norm(stress-previous[1]))
                passed=du<=u_atol+rtol*np.linalg.norm(uv) and ds<=stress_atol+rtol*np.linalg.norm(stress)
                consecutive=consecutive+1 if passed else 0
                if consecutive>=2: break
            previous=(uv.copy(),stress.copy())
        else: raise RuntimeError('Plastic source quadrature tolerance unmet; no certified result.')
        uu.append(uv); gg.append(grad); ss.append(stress)
        reports.append(dict(point=world.tolist(),inside=bool(inside),converged=True,
                            evaluations=count,last_displacement_change_m=du,
                            last_stress_change_kPa=ds,integration='support boundary only',
                            local_eigenstress_subtracted=local.tolist()))
    gradient=np.asarray(gg).reshape(-1,d,d)
    return SourceFields(np.asarray(uu).reshape(-1,d),gradient,(gradient+gradient.transpose(0,2,1))/2,
                        np.asarray(ss).reshape(-1,3,3),reports)


def support_fields(points,sources,mat,**controls):
    sources=list(sources); validate_supports([cell for cell,p in sources])
    points=np.asarray(points,float); d=mat.dimension
    if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all(): raise ValueError('Finite points matching material dimension required.')
    result=SourceFields(np.zeros((len(points),d)),np.zeros((len(points),d,d)),
                        np.zeros((len(points),d,d)),np.zeros((len(points),3,3)),[])
    for cell,p in sources:
        part=source_fields(points,cell,p,mat,**controls)
        result.displacement+=part.displacement; result.gradient+=part.gradient
        result.strain+=part.strain; result.stress+=part.stress; result.reports.extend(part.reports)
    return result
