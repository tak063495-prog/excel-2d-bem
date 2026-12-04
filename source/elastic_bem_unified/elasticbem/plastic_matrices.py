"""P6 constant-cell source matrices: integrate all tensor bases together.

Production integration remains on the closed support boundary. No volume
quadrature or approximation of the local self term is introduced.
"""
import numpy as np
from scipy.special import xlogy
from .material import kernels,gradients
from .plastic_integrals import _weak_face_rule
from .plastic_support import PolynomialStress
from .constitutive_mc import tensor


def _line_kelvin_integral(x,a,b,mat):
    """Exact constant-density 2D single layer, including its logarithmic self.

    Integrate log(sqrt(s*s+h*h)) and rr/r**2 in tangent/normal coordinates.
    xlogy defines the finite endpoint limit 0*log(0)=0. No small segment is
    deleted around the target, unlike a truncated self DE rule.
    """
    edge=b-a;length=np.linalg.norm(edge);t=edge/length;n=np.array([t[1],-t[0]])
    start=(a-x)@t;end=start+length;h=(a-x)@n;distance=abs(h)
    radii=np.hypot([start,end],distance);angles=np.arctan2([start,end],distance)
    primitive=xlogy([start,end],radii/mat.log_reference)-[start,end]+distance*angles
    log_integral=primitive[1]-primitive[0];normal_integral=distance*(angles[1]-angles[0])
    cross_integral=h*(np.log(radii[1])-np.log(radii[0])) if h!=0 else 0.
    dyad=(length-normal_integral)*np.outer(t,t)+normal_integral*np.outer(n,n)+cross_integral*(np.outer(t,n)+np.outer(n,t))
    return (-(3-4*mat.effective_nu)*log_integral*np.eye(2)+dyad)/(8*np.pi*mat.mu*(1-mat.effective_nu))


def constant_source_matrices(points,cell,mat,components,gradient=False,rtol=1e-10,
                             u_atol=1e-13,stress_atol=1e-8,max_points=5000000):
    points=np.asarray(points,float);d=mat.dimension;components=list(components)
    if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all() or cell.dimension!=d:
        raise ValueError('Finite source-matrix points must match the cell/material.')
    if not components or any(not isinstance(j,(int,np.integer)) or not 0<=j<6 for j in components):raise ValueError('Valid tensor components required.')
    if not np.isfinite([rtol,u_atol,stress_atol]).all() or not 0<rtol<1 or min(u_atol,stress_atol)<=0 or not isinstance(max_points,int) or isinstance(max_points,bool) or max_points<1:
        raise ValueError('Invalid source-matrix quadrature controls.')
    basis=np.array([PolynomialStress(cell.center,{(0,)*d:tensor(np.eye(6)[j])*mat.E}).effective(mat).coefficients[(0,)*d] for j in components])
    mesh=cell.mesh.recentered();origin=cell.vertices[0];count_basis=len(basis);uu=[];ee=[];reports=[]
    for world in points:
        x=world-origin;closest=[mesh.closest(e,x) for e in range(mesh.ne)]
        on_surface=min(distance for st,distance in closest)<=cell.scale*1e-10
        if gradient and on_surface:raise ValueError('Source-face strain needs an explicit side.')
        inside=mesh.inside(x) if gradient else False;previous=None;consecutive=0;count=0
        for level in range(9):
            value=np.zeros((d,count_basis));grad=np.zeros((d,d,count_basis))
            order=([12,20,32,48,72,112,128,192,256] if d==2 else [6,8,12,16,24,32,48,64,80])[level]
            for e,(st,distance) in enumerate(closest):
                own=distance<=cell.scale*1e-10
                if own and d==2:
                    a,b=mesh.curves[e][[0,-1]];edge=b-a;n=np.array([edge[1],-edge[0]])/np.linalg.norm(edge)
                    value+=_line_kelvin_integral(x,a,b,mat)@np.einsum('kij,j->ik',basis[:,:2,:2],n)
                    continue
                if own and d==3:s,w=_weak_face_rule(st,[32,48,80,128,192,256,384,512,768][level])
                else:s,w=mesh.integration_rule(e,x,self_param=st if own else None,level=level,order=order)
                keep=w>0;s,w=s[keep],w[keep];count+=len(w)
                if count>max_points:raise RuntimeError('Constant-source matrix quadrature budget exceeded.')
                for begin in range(0,len(w),16384):
                    y,j,n=mesh.geometry(e,s[begin:begin+16384]);weights=w[begin:begin+16384]*j
                    U,_=kernels(x[None],y,mat,traction=False)
                    traction=np.einsum('kij,qj->qik',basis[:,:d,:d],n)
                    value+=np.einsum('q,qij,qjk->ik',weights,U[0],traction)
                    if gradient:
                        dU,_=gradients(x,y,n,mat,traction=False)
                        grad+=np.einsum('q,qijl,qjk->ilk',weights,dU,traction)
            strain=(grad+grad.transpose(1,0,2))/2
            stress=mat.stress(np.moveaxis(strain,-1,0))-(basis if inside else 0.) if gradient else None
            if previous is not None:
                du=np.linalg.norm(value-previous[0],axis=0)
                passed=np.all(du<=u_atol+rtol*np.linalg.norm(value,axis=0))
                if gradient:
                    ds=np.linalg.norm(stress-previous[1],axis=(1,2))
                    passed=passed and np.all(ds<=stress_atol+rtol*np.linalg.norm(stress,axis=(1,2)))
                consecutive=consecutive+1 if passed else 0
                if consecutive>=2:break
            previous=(value.copy(),None if stress is None else stress.copy())
        else:raise RuntimeError(f'Constant-source matrix quadrature tolerance unmet: point={world.tolist()}, cell={cell.vertices.tolist()}, displacement_change={du.tolist()}, displacement_target={(u_atol+rtol*np.linalg.norm(value,axis=0)).tolist()}, stress_change={ds.tolist() if gradient else None}, evaluations={count}, consecutive={consecutive}.')
        uu.append(value);ee.append(strain);reports.append(dict(converged=True,evaluations=count,
                    displacement_last_change_m=du.tolist(),stress_last_change_kPa=ds.tolist() if gradient else None))
    return np.asarray(uu).reshape(-1,d,count_basis),np.asarray(ee).reshape(-1,d,d,count_basis),reports
