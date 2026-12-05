"""Certified P0 curved-cell boundary maps with scalar production fallback."""
import numpy as np
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.material import kernels
from elasticbem.plastic_integrals import source_displacement,source_fields
from elasticbem.plastic_support import PolynomialStress
from elasticbem.constitutive_mc import tensor


def matrices(points,cell,mat,gradient=False):
    if mat.dimension!=2 or mat.state!='plane_strain':raise ValueError('Initial curved maps require 2D plane strain.')
    points=np.asarray(points,float);indices=[0,1,2,3]
    if points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all():raise ValueError('Finite 2D target points required.')
    basis=np.array([tensor(np.eye(6)[i])*mat.E for i in indices])
    previous=None;consecutive=np.zeros(len(points),int);done=np.zeros(len(points),bool)
    displacement=np.zeros((len(points),2,4));strain=np.zeros((len(points),2,2,4))
    evaluations=0
    for order in (8,12,20,32,48,72,112):
        ids=np.flatnonzero(~done)
        if not len(ids):break
        x=points[ids];u=np.zeros((len(ids),2,4));g=np.zeros((len(ids),2,2,4))
        s,w=cell.mesh.regular_rule(order)
        for e in range(cell.mesh.ne):
            y,j,n=cell.mesh.geometry(e,s);traction=np.einsum('aij,qj->qia',basis[:,:2,:2],n)
            U,_=kernels(x,y,mat,traction=False)
            u+=np.einsum('q,nqij,qja->nia',w*j,U,traction)
            if gradient:
                r=y[None]-x[:,None];length=np.linalg.norm(r,axis=2);h=r/length[:,:,None]
                I=np.eye(2);constant=8*np.pi*mat.mu*(1-mat.nu)
                for axis in range(2):
                    value=(3-4*mat.nu)*I[None,None]*h[:,:,axis,None,None]
                    value-=np.einsum('i,nqj->nqij',I[:,axis],h)
                    value-=np.einsum('nqi,j->nqij',h,I[:,axis])
                    value+=2*h[:,:,:,None]*h[:,:,None,:]*h[:,:,axis,None,None]
                    dU=value/(constant*length[:,:,None,None])
                    g[:,:,axis,:]+=np.einsum('q,nqij,qja->nia',w*j,dU,traction)
            evaluations+=len(x)*len(w)
        eps=(g+g.transpose(0,2,1,3))/2
        packet=np.c_[u.reshape(len(ids),-1),eps.reshape(len(ids),-1)]
        if previous is not None:
            diff=packet-previous[ids]
            du=np.linalg.norm(diff[:,:8],axis=1)
            target_u=1e-13+1e-10*np.linalg.norm(packet[:,:8],axis=1)
            good=du<=target_u
            if gradient:
                de=mat.E*np.linalg.norm(diff[:,8:],axis=1)
                target_s=1e-8+1e-10*mat.E*np.maximum(1.,np.linalg.norm(packet[:,8:],axis=1))
                good&=de<=target_s
            consecutive[ids]=np.where(good,consecutive[ids]+1,0)
            accepted=consecutive[ids]>=2
            done[ids[accepted]]=True
        else:previous=np.zeros((len(points),packet.shape[1]))
        previous[ids]=packet;displacement[ids]=u;strain[ids]=eps
    fallback=np.flatnonzero(~done)
    for c,P in enumerate(basis):
        if not len(fallback):break
        poly=PolynomialStress(cell.center,{(0,0):P})
        if gradient:
            result=source_fields(points[fallback],cell,poly,mat)
            displacement[fallback,:,c]=result.displacement;strain[fallback,:,:,c]=result.strain
        else:displacement[fallback,:,c]=source_displacement(points[fallback],cell,poly,mat)[0]
    return displacement,strain,dict(evaluations=evaluations,scalar_fallbacks=len(fallback),two_changes_required=True)


def verify():
    from verify_curved_sources import CurvedSector
    from elasticbem.material import Material
    from cylinder_geometry_audit import OUT
    from relocate_case3 import write
    cell=CurvedSector(1.,1.3,.2,.65);mat=Material(30000.,.3,2,'plane_strain')
    x=np.array([cell.center,[1.7,.1]])
    u,e,report=matrices(x,cell,mat,True);errors=[]
    for c,i in enumerate([0,1,2,3]):
        P=tensor(np.eye(6)[i])*mat.E
        ref=source_fields(x,cell,PolynomialStress(cell.center,{(0,0):P}),mat)
        np.testing.assert_allclose(u[:,:,c],ref.displacement,rtol=1e-9,atol=1e-12)
        error=float(mat.E*np.max(abs(e[:,:,:,c]-ref.strain)))
        assert error<1e-6,error;errors.append(error)
    write(OUT/'C3/matrix_regression.json',dict(status='PASS',stress_scaled_strain_differences=errors,quadrature=report))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
