"""Fresh P0 boundary quadrature, vectorized over targets with scalar fallback."""
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'source/elastic_bem_unified'))
from scipy.optimize import brentq
from elasticbem.meshes import geom_line
from elasticbem.material import kernels
from elasticbem.plastic_integrals import source_displacement,source_fields


def contains(points,cell):
    if hasattr(cell,'direction_segments'):return cell.contains(points)
    key=np.asarray(points,float).tobytes();cache=getattr(cell,'_actual_inside_cache',{})
    if key in cache:return cache[key]
    r=np.linalg.norm(points,axis=1);angle=np.arctan2(points[:,1],points[:,0]);inside=np.zeros(len(points),bool)
    angular_tol=1e-10*cell.scale/np.maximum(r,1e-300)
    for i in np.flatnonzero((angle>=cell.lo-angular_tol)&(angle<=cell.hi+angular_tol)&(r>0)):
        target=points[i]/r[i]
        def cross(s):
            g=geom_line(np.array([[s]]),2)[0][0]@cell.direction_controls
            return g[0]*target[1]-g[1]*target[0]
        s=-1. if abs(angle[i]-cell.lo)<=angular_tol[i] else 1. if abs(angle[i]-cell.hi)<=angular_tol[i] else brentq(cross,-1.,1.,xtol=1e-14)
        g=geom_line(np.array([[s]]),2)[0][0]@cell.direction_controls;rho=r[i]/np.linalg.norm(g)
        if min(abs(rho-cell.a),abs(rho-cell.b))<1e-10*cell.scale or (cell.a<=rho<=cell.b and min(abs(angle[i]-cell.lo),abs(angle[i]-cell.hi))<=angular_tol[i]):
            raise ValueError('Specify a side for a source-interface stress.')
        inside[i]=cell.a<rho<cell.b and cell.lo<angle[i]<cell.hi
    if len(cache)>1:cache.clear()
    cache[key]=inside;cell._actual_inside_cache=cache
    return inside


def evaluate(points,cell,P,mat,gradient=False):
    if mat.dimension!=2 or mat.state!='plane_strain' or set(P.coefficients)!={(0,0)}:
        raise ValueError('Fresh curved batch supports constant plane-strain sources only.')
    points=np.asarray(points,float)
    if points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all():raise ValueError('Finite 2D points required.')
    eigen=P.evaluate(cell.center[None])[0];local=np.zeros((len(points),3,3))
    if not np.any(eigen):
        return np.zeros((len(points),2)),local,dict(exact_zero_source=True,scalar_fallbacks=0)
    if gradient:local[contains(points,cell)]=eigen
    u=np.zeros((len(points),2));stress=np.zeros((len(points),3,3));previous_u=u.copy();previous_s=stress.copy()
    streak=np.zeros(len(points),int);done=np.zeros(len(points),bool)
    for level,order in enumerate((12,20,32,48,72,112,128)):
        ids=np.flatnonzero(~done)
        if not len(ids):break
        x=points[ids];value=np.zeros((len(ids),2));grad=np.zeros((len(ids),2,2));s,w=cell.mesh.regular_rule(order)
        for e in range(cell.mesh.ne):
            y,j,n=cell.mesh.geometry(e,s);traction=n@eigen[:2,:2].T
            U,_=kernels(x,y,mat,traction=False);value+=np.einsum('q,nqij,qj->ni',w*j,U,traction)
            if gradient:
                r=y[None]-x[:,None];length=np.linalg.norm(r,axis=2);h=r/length[:,:,None];I=np.eye(2)
                for axis in range(2):
                    d=(3-4*mat.nu)*I[None,None]*h[:,:,axis,None,None]
                    d-=np.einsum('i,nqj->nqij',I[:,axis],h)+np.einsum('nqi,j->nqij',h,I[:,axis])
                    d+=2*h[:,:,:,None]*h[:,:,None,:]*h[:,:,axis,None,None]
                    d/=8*np.pi*mat.mu*(1-mat.nu)*length[:,:,None,None]
                    grad[:,:,axis]+=np.einsum('q,nqij,qj->ni',w*j,d,traction)
        sv=mat.stress((grad+grad.transpose(0,2,1))/2)-local[ids]
        if level:
            good=np.linalg.norm(value-previous_u[ids],axis=1)<=1e-15+1e-12*np.linalg.norm(value,axis=1)
            if gradient:good&=np.linalg.norm(sv-previous_s[ids],axis=(1,2))<=1e-10+1e-12*np.linalg.norm(sv,axis=(1,2))
            streak[ids]=np.where(good,streak[ids]+1,0);done[ids[streak[ids]>=2]]=True
        previous_u[ids]=value;previous_s[ids]=sv;u[ids]=value;stress[ids]=sv
    remaining=np.flatnonzero(~done)
    if len(remaining):
        if gradient:
            ref=source_fields(points[remaining],cell,P,mat,rtol=1e-12,u_atol=1e-15,stress_atol=1e-10)
            u[remaining]=ref.displacement;stress[remaining]=ref.stress
        else:u[remaining]=source_displacement(points[remaining],cell,P,mat,rtol=1e-12,atol=1e-15)[0]
    return u,stress,dict(scalar_fallbacks=len(remaining),two_changes_required=True,u_atol=1e-15,stress_atol=1e-10,rtol=1e-12)


def verify():
    from verify_curved_sources import CurvedSector
    from elasticbem.material import Material
    from elasticbem.plastic_support import PolynomialStress
    from cylinder_geometry_audit import OUT
    from relocate_case3 import write
    cell=CurvedSector(1.,1.25,.2,.35);mat=Material(30000.,.3,2,'plane_strain')
    zero=PolynomialStress(cell.center,{(0,0):np.zeros((3,3))})
    zu,zs,zr=evaluate(cell.mesh.x,cell,zero,mat,True)
    assert not np.any(zu) and not np.any(zs) and zr['exact_zero_source']
    r,t=np.meshgrid([.99,1.0001,1.12,1.2499,1.26],[.19,.23,.29,.36],indexing='ij')
    points=np.c_[r.ravel()*np.cos(t.ravel()),r.ravel()*np.sin(t.ravel())]
    mask=contains(points,cell);assert np.array_equal(mask,[cell.mesh.inside(x) for x in points])
    outside=np.array([[2*np.cos(cell.lo),2*np.sin(cell.lo)]])
    assert not contains(outside,cell)[0]
    for radius,angle in ((1.12,cell.lo),(1.12,cell.hi),(cell.a,(cell.lo+cell.hi)/2),(cell.b,(cell.lo+cell.hi)/2)):
        if radius in (cell.a,cell.b):
            g=cell.direction_controls[1];point=radius*g
        else:point=radius*np.array([np.cos(angle),np.sin(angle)])
        try:contains(np.array([point]),cell)
        except ValueError:pass
        else:raise AssertionError('Source-face stress did not require a side.')
    rows=[]
    for scale in (.001,1.,50.):
        eigen=scale*np.array([[2.,.7,0.],[.7,-1.,0.],[0.,0.,.3]])
        poly=PolynomialStress(cell.center,{(0,0):eigen});u,s,report=evaluate(points,cell,poly,mat,True)
        ref=source_fields(points,cell,poly,mat)
        np.testing.assert_allclose(u,ref.displacement,rtol=1e-8,atol=1e-12)
        np.testing.assert_allclose(s,ref.stress,rtol=1e-8,atol=1e-8)
        rows.append(dict(scale=scale,stress_difference=float(np.max(abs(s-ref.stress))),displacement_difference=float(np.max(abs(u-ref.displacement))),quadrature=report))
    boundary=cell.mesh.x;poly=PolynomialStress(cell.center,{(0,0):eigen})
    u,_,report=evaluate(boundary,cell,poly,mat);ref=source_displacement(boundary,cell,poly,mat)[0]
    np.testing.assert_allclose(u,ref,rtol=1e-8,atol=1e-12)
    write(OUT/'C3/actual_source_batch_regression.json',dict(status='PASS',rows=rows,boundary_displacement_difference=float(np.max(abs(u-ref))),boundary_quadrature=report,
        scope='Fresh actual eigenstress quadrature, tighter than original scalar controls; no assembly maps reused.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
