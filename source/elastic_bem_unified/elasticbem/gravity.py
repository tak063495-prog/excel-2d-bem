"""Constant body force in a finite closed region, using surface integrals only.

Coordinates passed to integrand are in one common local frame. In 2D the
Kelvin logarithm needs its area correction. Gradients are target derivatives.
"""
import numpy as np
from .material import kernels, gradients
from .rules import triangle_self


def integrand(x,y,n,mat,gradient=False):
    r=y-x
    rn=np.einsum('qi,qi->q',r,n)
    U,_=kernels(x[None],y,mat,traction=False)
    displacement=.5*rn[:,None]*np.einsum('qij,j->qi',U[0],mat.body_force)
    if mat.dimension==2:
        a=(3-4*mat.effective_nu)/(8*np.pi*mat.mu*(1-mat.effective_nu))
        displacement+=.25*a*rn[:,None]*mat.body_force
    if not gradient: return displacement
    dU,_=gradients(x,y,n,mat,traction=False)
    grad=rn[:,None,None]*np.einsum('qijl,j->qil',dU,mat.body_force)
    return displacement,grad


def boundary_rhs(mesh,mat,rtol=1e-10,atol=1e-13,max_level=6):
    """Volume displacement source at all boundary field nodes.

    Require two successive integral refinements to agree. A failure raises
    rather than feeding an unverified load vector into the mechanical solve.
    Existing displacement, self-DE exclusion and kernel guards are unchanged.
    """
    if mat.dimension!=mesh.dimension: raise ValueError('Material/mesh dimensions must match.')
    if not np.isfinite([rtol,atol]).all() or not 0<rtol<1 or atol<=0 or not isinstance(max_level,int) or not 2<=max_level<=6:
        raise ValueError('Gravity quadrature requires 0<rtol<1, atol>0, max_level in 2..6.')
    local=mesh.recentered()
    result=np.zeros_like(local.x)
    if mat.gamma==0: return result,dict(converged=True,active=False)
    error_max=0.; evaluations=0
    for i,x in enumerate(local.x):
        previous=None; consecutive=0
        for level in range(max_level+1):
            total=np.zeros(mat.dimension)
            order=([12,20,32,48,72,112,128] if mat.dimension==2 else [6,8,12,16,24,32,48])[level]
            for e in range(local.ne):
                own=i//local.nfield==e
                param=local.param_nodes[i%local.nfield] if own else None
                # On an exactly flat own face r.n vanishes identically. Skip
                # this zero contribution without evaluating a singular kernel.
                source_normal=local.normal[e*local.nfield]
                if np.all((local.curves[e]-x)@source_normal==0):
                    continue
                if own and mat.dimension==3:
                    self_order=local.self_order+8*level
                    if self_order>128: raise RuntimeError('Gravity self quadrature cannot be refined beyond order 128.')
                    s,w=triangle_self(param,self_order)
                else:
                    s,w=local.integration_rule(e,x,self_param=param,level=level,order=order)
                y,j,n=local.geometry(e,s)
                if own and np.any(np.all(y==x,axis=1)):
                    total+=(w*j)@integrand(np.zeros(mat.dimension),local.separation(e,s,x,param),n,mat)
                else:total+=(w*j)@integrand(x,y,n,mat)
                evaluations+=len(w)
            if previous is not None:
                error=float(np.linalg.norm(total-previous))
                consecutive=consecutive+1 if error<=atol+rtol*np.linalg.norm(total) else 0
                if consecutive>=2:
                    error_max=max(error_max,error); result[i]=total
                    break
            previous=total
        else:
            raise RuntimeError(f'Gravity quadrature tolerance unmet at boundary field {i}; last change {error:g} m.')
    return result,dict(converged=True,active=True,evaluations=evaluations,
                       max_last_change_m=error_max,relative_tolerance=rtol,
                       absolute_tolerance_m=atol,integration='closed boundary; no volume quadrature')


def measure(mesh):
    """Signed region area/volume from the closed surface in local coordinates."""
    mesh=mesh.recentered(); total=0.
    s,w=mesh.regular_rule(32 if mesh.dimension==2 else 16)
    for e in range(mesh.ne):
        y,j,n=mesh.geometry(e,s)
        total+=(w*j)@np.einsum('qi,qi->q',y,n)/mesh.dimension
    return float(total)
