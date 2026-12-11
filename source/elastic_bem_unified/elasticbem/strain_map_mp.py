"""Optional high-precision panel quadrature after binary64 refinement stalls.

All geometric differences and Kelvin derivatives are evaluated at 50 decimal
digits. The stored matrix remains binary64; its storage roundoff is reported
separately and final physical field/residual checks remain mandatory.
"""
from functools import lru_cache
import numpy as np


@lru_cache(maxsize=8)
def _rule(n):
    import mpmath
    ctx=mpmath.mp.clone();ctx.dps=50
    x,w=ctx.gauss_quadrature(n,'legendre')
    return ctx,tuple(x),tuple(w)


def panel_map(mesh,element,world,Nref,nearest,mat,u_scale,t_scale,tolerance,max_points):
    if mesh.dimension!=2 or mesh.order!=2:raise ValueError('High-precision map fallback requires a quadratic 2D panel.')
    previous=None;consecutive=0;evaluations=0;storage=0.
    closest,distance=mesh.closest(element,np.asarray(world))
    half=mesh.element_length[element]/2;eta=max(distance/max(half,1e-300),1e-12);st=float(closest[0])
    # Geometric panels must reach the far endpoints. Stopping at 16*eta
    # leaves a huge last interval whose endpoint still contains a sharp tail.
    offsets=[];multiple=1.
    while multiple*eta<4:
        offsets.append(multiple*eta);multiple*=4
    marks=sorted(set([-1.,1.,max(-1.,min(1.,st))]+[max(-1.,min(1.,st+s*offset)) for s in [-1,1] for offset in offsets]))
    for order in [20,32,48,72,112]:
        ctx,nodes,weights=_rule(order);M=ctx.mpf;zero=M(0);one=M(1)
        curve=[[M(float(v)) for v in row] for row in mesh.curves[element]];target=[M(float(v)) for v in world]
        field_nodes=[M(float(v)) for v in mesh.param_nodes[:,0]];reference=[M(float(v)) for v in Nref]
        nu=M(mat.effective_nu);mu=M(mat.mu);lam=M(mat.lam);alpha=1-2*nu;kappa=3-4*nu
        force=[M(float(v)) for v in mat.body_force];value=[zero]*60
        for lo,hi in zip(marks,marks[1:]):
            if hi==lo:continue
            center=(M(lo)+M(hi))/2;radius=(M(hi)-M(lo))/2
            for node,weight in zip(nodes,weights):
                evaluations+=1
                if evaluations>max_points:raise RuntimeError('High-precision strain-map point budget exceeded.')
                s=center+radius*node;N=[s*(s-1)/2,1-s*s,s*(s+1)/2];dN=[s-M('.5'),-2*s,s+M('.5')]
                relative=[sum(N[k]*(curve[k][i]-target[i]) for k in range(3)) for i in range(2)]
                derivative=[sum(dN[k]*curve[k][i] for k in range(3)) for i in range(2)];jac=ctx.sqrt(sum(v*v for v in derivative))
                normal=[derivative[1]/jac,-derivative[0]/jac];R=ctx.sqrt(sum(v*v for v in relative));h=[v/R for v in relative];hn=sum(a*b for a,b in zip(h,normal));rn=R*hn
                basis=[ctx.fprod([(s-field_nodes[j])/(field_nodes[k]-field_nodes[j]) for j in range(3) if j!=k]) for k in range(3)]
                ww=weight*radius*jac
                for i in range(2):
                    for j in range(2):
                        delta=one if i==j else zero
                        F=alpha*(delta*hn-h[i]*normal[j]+h[j]*normal[i])+2*h[i]*h[j]*hn
                        for l in range(2):
                            di=one if i==l else zero;dj=one if j==l else zero
                            dhi=di-h[i]*h[l];dhj=dj-h[j]*h[l];dhn=normal[l]-hn*h[l]
                            a=kappa*delta*h[l]-di*h[j]-h[i]*dj+2*h[i]*h[j]*h[l]
                            dU=a/(8*ctx.pi*mu*(1-nu)*R)
                            dF=alpha*(delta*dhn-dhi*normal[j]+dhj*normal[i])+2*((dhi*h[j]+h[i]*dhj)*hn+h[i]*h[j]*dhn)
                            dT=(dF-F*h[l])/(4*ctx.pi*(1-nu)*R*R)
                            for k in range(3):
                                col=2*k+j;index=(2*i+l)*6+col
                                value[index]-=ww*dT*(basis[k]-(reference[k] if nearest else 0))
                                value[24+index]+=ww*dU*basis[k]
                            if not nearest:value[48+(2*i+l)*2+j]+=ww*dT
                            value[56+2*i+l]+=ww*rn*dU*force[j]
        def packed(v):
            columns=[]
            for offset,count,scale in [(0,6,M(u_scale)),(24,6,M(t_scale)),(48,2,M(u_scale)),(56,1,one)]:
                for j in range(count):
                    g=[[v[offset+(2*i+l)*count+j]*scale for l in range(2)] for i in range(2)]
                    tr=g[0][0]+g[1][1];shear=mu*(g[0][1]+g[1][0])
                    columns.append([2*mu*g[0][0]+lam*tr,shear,shear,2*mu*g[1][1]+lam*tr,lam*tr])
            return columns
        current=packed(value)
        if previous is not None:
            change=[ctx.sqrt(sum((a-b)**2 for a,b in zip(v,p))) for v,p in zip(current,previous)]
            consecutive=consecutive+1 if max(change)<=tolerance else 0
            if consecutive>=2:
                rounded=packed([M(float(v)) for v in value]);storage=float(max(ctx.sqrt(sum((a-b)**2 for a,b in zip(v,r))) for v,r in zip(current,rounded)))
                array=np.array([float(v) for v in value])
                return (array[:24].reshape(2,2,6),array[24:48].reshape(2,2,6),array[48:56].reshape(2,2,2),array[56:].reshape(2,2),
                    dict(method='mp_gauss_50_digits',evaluations=evaluations,maximum_column_stress_change_kPa=float(max(change)),binary64_storage_roundoff_kPa=storage))
        previous=current
    error=RuntimeError('High-precision strain-map quadrature tolerance unmet.')
    error.report=dict(point=np.asarray(world).tolist(),element=element,distance=float(distance),element_length=float(half*2),
                      tolerance_kPa=float(tolerance),maximum_column_stress_change_kPa=float(max(change)),evaluations=evaluations)
    raise error
