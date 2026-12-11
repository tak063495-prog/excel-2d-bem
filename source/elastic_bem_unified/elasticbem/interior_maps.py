"""P6 reusable boundary strain maps; integrate local field bases once per point."""
import math
import numpy as np
from .material import gradients
from .precision import QuadraturePolicy


def _stress_columns(gradient,mat):
    strain=(gradient+gradient.transpose(1,0,2))/2
    return mat.stress(np.moveaxis(strain,-1,0)).reshape(gradient.shape[-1],9)


def _accurate_sum(values):
    return np.array([math.fsum(column) for column in values.reshape(len(values),-1).T]).reshape(values.shape[1:])


class BoundaryStrainMap:
    def __init__(self,points,mesh,mat,u_scale=1.,t_scale=1.,stress_tol=1e-5,max_points=2000000,max_levels=7,high_precision_fallback=False):
        if getattr(mesh,'requires_body_patch_sources',False):raise ValueError('Interior strain maps for body patches are not implemented.')
        points=np.asarray(points,float);d=mat.dimension;k=mesh.nfield;n=mesh.x.size
        if points.ndim!=2 or points.shape[1]!=d or not np.isfinite(points).all():raise ValueError('Finite strain-map points required.')
        if not np.isfinite([u_scale,t_scale,stress_tol]).all() or min(u_scale,t_scale,stress_tol)<=0:raise ValueError('Positive strain-map scales/tolerance required.')
        if not isinstance(max_levels,int) or isinstance(max_levels,bool) or not 3<=max_levels<=10:raise ValueError('Strain-map refinement levels must be an integer in [3,10].')
        policy=QuadraturePolicy(stress_tol=stress_tol,max_points=max_points)
        local=mesh.recentered();self.points=points.copy();self.reports=[];GU=[];GT=[];GB=[]
        for world in points:
            x=world-mesh.vertices[0];geoms=[local.closest(e,x) for e in range(local.ne)]
            if not local.inside(x) or min(distance/local.element_length[e] for e,(st,distance) in enumerate(geoms))<=policy.min_distance_ratio:
                raise ValueError('Strain-map point must be strictly inside the host.')
            near=int(np.argmin([distance for st,distance in geoms]));Nref=local.shape(geoms[near][0][None])[0]
            tolerance=stress_tol/(local.ne*(1+sum(abs(Nref))))
            gu=np.zeros((d,d,n));gt=np.zeros_like(gu);body=np.zeros((d,d));details=[]
            for e,(st,distance) in enumerate(geoms):
                first='de' if distance/local.element_length[e]<policy.near_ratio else 'gauss';count=0;passed=False
                methods=([first,'de'] if first=='gauss' else [first])
                if d==2:methods=methods+['de_relative']
                for method in methods:
                    previous=None;consecutive=0
                    for level in range(max_levels):
                        order=([8,12,20,32,48,72,112,160,224,320] if d==2 else [4,6,8,12,16,24,32,48,64,96])[level]
                        s,w=local.integration_rule(e,x,method='de' if method=='de_relative' else method,level=level,order=order);count+=len(w)
                        if count>max_points:raise RuntimeError('Boundary strain-map quadrature budget exceeded.')
                        u=np.zeros((d,d,k*d));t=np.zeros_like(u);ref=np.zeros((d,d,d));b=np.zeros((d,d))
                        for begin in range(0,len(w),16384):
                            z=s[begin:begin+16384];y,j,normal=local.geometry(e,z);weights=w[begin:begin+16384]*j;N=local.shape(z)
                            if method=='de_relative':
                                # Retry only a failed 2D element. Form y-x in
                                # element-local coordinates before rounding y.
                                relative=local.separation(e,z,x)
                                dU,dT=gradients(np.zeros(d),relative,normal,mat)
                            else:dU,dT=gradients(x,y,normal,mat)
                            # Match fields()'s rigid-displacement subtraction
                            # before integration on the nearest face. This
                            # avoids subtracting large near-face integrals.
                            deltaN=N-Nref if e==near else N
                            if method=='de_relative':
                                u-=_accurate_sum(np.einsum('q,qijl,qk->qilkj',weights,dT,deltaN)).reshape(d,d,k*d)
                                t+=_accurate_sum(np.einsum('q,qijl,qk->qilkj',weights,dU,N)).reshape(d,d,k*d)
                                if e!=near:ref+=_accurate_sum(weights[:,None,None,None]*dT).transpose(0,2,1)
                            else:
                                u-=np.einsum('q,qijl,qk->ilkj',weights,dT,deltaN).reshape(d,d,k*d)
                                t+=np.einsum('q,qijl,qk->ilkj',weights,dU,N).reshape(d,d,k*d)
                                if e!=near:ref+=np.einsum('q,qijl->ilj',weights,dT)
                            if mat.gamma:
                                rn=np.einsum('qi,qi->q',relative if method=='de_relative' else y-x,normal)
                                b+=np.einsum('q,q,qijl,j->il',weights,rn,dU,mat.body_force)
                        packed=np.concatenate([_stress_columns(u*u_scale,mat),_stress_columns(t*t_scale,mat),
                                               _stress_columns(ref*u_scale,mat),_stress_columns(b[:,:,None],mat)])
                        if previous is not None:
                            error=np.linalg.norm(packed-previous,axis=1)
                            consecutive=consecutive+1 if np.all(error<=tolerance) else 0
                            if consecutive>=2:passed=True;break
                        previous=packed.copy()
                    if passed:break
                if not passed:
                    if high_precision_fallback and d==2:
                        from .strain_map_mp import panel_map
                        u,t,ref,b,mp_report=panel_map(mesh,e,world,Nref,e==near,mat,u_scale,t_scale,tolerance,max_points-count)
                        passed=True;method=mp_report['method'];count+=mp_report['evaluations']
                        error=np.array([mp_report['maximum_column_stress_change_kPa']])
                    else:mp_report=None
                else:mp_report=None
                if not passed:
                    exc=RuntimeError('Boundary strain-map quadrature tolerance unmet.')
                    exc.report=dict(point=world.tolist(),element=e,distance=float(distance),element_length=float(local.element_length[e]),
                                    tolerance_kPa=float(tolerance),maximum_column_stress_change_kPa=float(max(error)),
                                    worst_column=int(np.argmax(error)),evaluations=count,method=method,
                                    u_scale=float(u_scale),t_scale=float(t_scale))
                    raise exc
                rows=slice(e*k*d,(e+1)*k*d);gu[:,:,rows]+=u;gt[:,:,rows]+=t
                nearest=slice(near*k*d,(near+1)*k*d)
                gu[:,:,nearest]+=np.einsum('ilj,k->ilkj',ref,Nref).reshape(d,d,k*d)
                body+=b;details.append(dict(element=e,method=method,evaluations=count,maximum_column_stress_change_kPa=float(max(error)),**({'high_precision':mp_report} if mp_report is not None else {})))
            GU.append((gu+gu.transpose(1,0,2))/2);GT.append((gt+gt.transpose(1,0,2))/2);GB.append((body+body.T)/2)
            self.reports.append(dict(point=world.tolist(),converged=True,elements=details))
        indices=[(0,0),(1,1),(0,1)] if d==2 else [(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)]
        self.U=np.array([[g[i,j] for i,j in indices] for g in GU]).reshape(len(points)*len(indices),n)
        self.T=np.array([[g[i,j] for i,j in indices] for g in GT]).reshape(len(points)*len(indices),n)
        self.body=np.array([[g[i,j] for i,j in indices] for g in GB]).ravel()

    def apply(self,u,t,gravity=False):
        return self.U@np.asarray(u).ravel()+self.T@np.asarray(t).ravel()+(self.body if gravity else 0.)
