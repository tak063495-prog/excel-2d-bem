"""Constant 2D eigenstress potentials from exact straight-line primitives.

The target derivative is evaluated analytically before the local -P stress
term. Faces still have two stress limits and require an explicit offset.
"""
import numpy as np
from scipy.special import xlogy
from .plastic_integrals import SourceFields


def line_potential(points,a,b,mat):
    edge=b-a;length=np.linalg.norm(edge);t=edge/length;n=np.array([t[1],-t[0]])
    relative=a-points;start=relative@t;end=start+length;h=relative@n;distance=abs(h)
    radii=np.hypot(np.c_[start,end],distance[:,None]);angles=np.arctan2(np.c_[start,end],distance[:,None])
    primitive=xlogy(np.c_[start,end],radii/mat.log_reference)-np.c_[start,end]+distance[:,None]*angles
    log_integral=primitive[:,1]-primitive[:,0];angular=angles[:,1]-angles[:,0]
    normal_integral=distance*angular
    logs=np.log(np.maximum(radii,np.finfo(float).tiny)/mat.log_reference);delta_log=logs[:,1]-logs[:,0]
    cross_integral=h*delta_log
    tt=np.outer(t,t);nn=np.outer(n,n);tn=np.outer(t,n)+np.outer(n,t);I=np.eye(2)
    coefficient=1/(8*np.pi*mat.mu*(1-mat.effective_nu));kappa=3-4*mat.effective_nu
    U=coefficient*(-kappa*log_integral[:,None,None]*I+(length-normal_integral)[:,None,None]*tt+normal_integral[:,None,None]*nn+cross_integral[:,None,None]*tn)
    # Endpoints are singular only for stress. The caller rejects face points;
    # safe denominators also permit using U alone at a face endpoint.
    inverse=1/np.maximum(radii,np.sqrt(np.finfo(float).tiny))**2
    A=h*h*(inverse[:,0]-inverse[:,1]);B=h*(start*inverse[:,0]-end*inverse[:,1])
    C=-np.sign(h)*angular-B
    tangent=coefficient*(kappa*delta_log[:,None,None]*I+A[:,None,None]*(nn-tt)+B[:,None,None]*tn)
    normal=coefficient*(kappa*(np.sign(h)*angular)[:,None,None]*I+C[:,None,None]*(nn-tt)+(A-delta_log)[:,None,None]*tn)
    derivative=tangent[:,:,:,None]*t+normal[:,:,:,None]*n
    condition=1+length/np.maximum(radii.min(axis=1),np.sqrt(np.finfo(float).tiny))
    bound=128*np.finfo(float).eps*coefficient*(kappa*(1+np.sum(abs(logs),axis=1))+4+condition)
    displacement_bound=128*np.finfo(float).eps*coefficient*(kappa*np.sum(abs(primitive),axis=1)+abs(length-normal_integral)+abs(normal_integral)+2*abs(cross_integral))
    return U,derivative,displacement_bound,bound


def constant_source_fields(points,cell,polynomial,mat):
    points=np.asarray(points,float)
    if mat.dimension!=2 or cell.dimension!=2 or points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all() or polynomial.degree!=0:
        raise ValueError('Finite 2D points and a constant 2D eigenstress source required.')
    p=polynomial.effective(mat).coefficients[(0,0)];local=points-cell.vertices[0];vertices=cell.vertices-cell.vertices[0]
    u=np.zeros((len(points),2));gradient=np.zeros((len(points),2,2));ue=np.zeros(len(points));se=np.zeros(len(points))
    for a,b in zip(vertices,np.roll(vertices,-1,axis=0)):
        edge=b-a;length=np.linalg.norm(edge);t=edge/length;n=np.array([t[1],-t[0]])
        parameter=np.clip((local-a)@t,0,length);nearest=a+parameter[:,None]*t
        if np.any(np.linalg.norm(local-nearest,axis=1)<=cell.scale*1e-10):
            raise ValueError('Support-face stress needs an explicit interior or exterior offset.')
        U,DU,ub,gb=line_potential(local,a,b,mat);traction=p[:2,:2]@n
        u+=np.einsum('qij,j->qi',U,traction);gradient+=np.einsum('qijl,j->qil',DU,traction)
        ue+=ub*np.linalg.norm(traction);se+=gb*np.linalg.norm(traction)
    strain=(gradient+gradient.transpose(0,2,1))/2
    inside=np.all(local@cell.equations[:,:2].T+cell.equations[:,2]<0,axis=1)
    stress=mat.stress(strain)-inside[:,None,None]*p
    se=se*(2*mat.mu+3*abs(mat.lam))+128*np.finfo(float).eps*inside*np.linalg.norm(p)
    reports=[dict(converged=True,method='analytic constant 2D source',point=x.tolist(),displacement_roundoff_estimate_m=float(a),stress_roundoff_estimate_kPa=float(b)) for x,a,b in zip(points,ue,se)]
    return SourceFields(u,gradient,strain,stress,reports)
