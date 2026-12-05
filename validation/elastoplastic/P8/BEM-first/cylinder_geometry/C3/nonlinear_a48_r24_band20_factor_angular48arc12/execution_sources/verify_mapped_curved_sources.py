"""Independent volume, patch, subdivision and matrix oracles for mapped cells."""
import numpy as np
from relocate_case3 import write,digest,HERE
from cylinder_geometry_audit import OUT
from verify_curved_sources import CurvedSector,volume_u
from mapped_curved_sources import MappedCurvedSector
from elasticbem.meshes import geom_line
from elasticbem.material import Material,kernels
from elasticbem.plastic_support import PolynomialStress
from elasticbem.plastic_integrals import source_fields
from elasticbem.constitutive_mc import tensor
from curved_source_matrices import matrices
from curved_actual_sources import evaluate,contains


def circle_pieces(lo,hi,count):
    angles=np.linspace(lo,hi,count+1)
    return [[a,b,np.c_[np.cos([a,(a+b)/2,b]),np.sin([a,(a+b)/2,b])].tolist()] for a,b in zip(angles,angles[1:])]


def representation(point,cell,mat,degree):
    s,w=cell.mesh.regular_rule(96);value=np.zeros(2)
    for e in range(cell.mesh.ne):
        y,j,n=cell.mesh.geometry(e,s);_,D=kernels(point[None],y,mat);T=np.einsum('qijk,qk->qij',D[0],n)
        u=np.c_[.0002*y[:,0]**(degree+1),-.0001*y[:,1]**(degree+1)]
        value-=np.einsum('q,qij,qj->i',w*j,T,u)
    return value


def main():
    mat=Material(30000.,.3,2,'plane_strain');parent=CurvedSector(1.,1.25,.2,.35);children=[]
    cuts=np.linspace(-1.,1.,4)
    for a,b in zip(cuts,cuts[1:]):
        g=geom_line(np.array([[a],[(a+b)/2],[b]]),2)[0]@parent.direction_controls
        lo=float(np.arctan2(g[0,1],g[0,0]));hi=float(np.arctan2(g[2,1],g[2,0]));children.append(MappedCurvedSector(1.,1.25,lo,hi,[[lo,hi,g]]))
    np.testing.assert_allclose(sum(c.measure for c in children),parent.measure,rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(sum((c.measure*c.center for c in children)),parent.measure*parent.center,rtol=1e-12,atol=1e-14)
    P=np.array([[2.,.7,0.],[.7,-1.,0.],[0.,0.,.3]]);points=np.array([parent.center,[1.7,.1]])
    expected=source_fields(points,parent,PolynomialStress(parent.center,{(0,0):P}),mat);u=np.zeros((2,2));stress=np.zeros((2,3,3))
    for cell in children:
        result=source_fields(points,cell,PolynomialStress(cell.center,{(0,0):P}),mat);u+=result.displacement;stress+=result.stress
    np.testing.assert_allclose(u,expected.displacement,rtol=1e-8,atol=1e-12);np.testing.assert_allclose(stress,expected.stress,rtol=1e-8,atol=1e-8)
    rows=[]
    fixtures=[children[0],MappedCurvedSector(1.,1.3,.2,.65,circle_pieces(.2,.65,2)),MappedCurvedSector(1.,1.3,.2,.65,circle_pieces(.2,.65,4))]
    for cell in fixtures:
        y,w=cell.volume_rule(40);np.testing.assert_allclose(sum(w),cell.measure,rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose((w@y)/sum(w),cell.center,rtol=1e-12,atol=1e-13)
        query=np.array([cell.center,[1.7,.1]])
        assert np.array_equal(contains(query,cell),[cell.mesh.inside(x) for x in query])
        for degree in (0,1,2):
            coefficients={}
            for exponent,eps in [((degree,0),np.diag([.0002*(degree+1),0.])),((0,degree),np.diag([0.,-.0001*(degree+1)]))]:
                coefficients[exponent]=coefficients.get(exponent,np.zeros((3,3)))+mat.stress(eps)
            poly=PolynomialStress([0.,0.],coefficients);ref=source_fields(query,cell,poly,mat)
            coarse=volume_u(query[1],cell,poly,mat,24);fine=volume_u(query[1],cell,poly,mat,48)
            np.testing.assert_allclose(coarse,fine,rtol=1e-10,atol=1e-13);np.testing.assert_allclose(ref.displacement[1],fine,rtol=1e-9,atol=1e-12)
            x=cell.center;h=1e-5;uv=representation(x,cell,mat,degree);grad=np.column_stack([(representation(x+h*np.eye(2)[j],cell,mat,degree)-representation(x-h*np.eye(2)[j],cell,mat,degree))/(2*h) for j in range(2)])
            sigma=mat.stress((grad+grad.T)/2)+ref.stress[0];exact=np.array([.0002*x[0]**(degree+1),-.0001*x[1]**(degree+1)])
            error=float(np.linalg.norm(sigma));assert error<1e-7;np.testing.assert_allclose(uv+ref.displacement[0],exact,rtol=1e-7,atol=1e-10)
            rows.append(dict(pieces=len(cell.direction_segments),degree=degree,patch_stress_error=error))
        poly=PolynomialStress(cell.center,{(0,0):P});bu,bs,_=evaluate(query,cell,poly,mat,True);ref=source_fields(query,cell,poly,mat)
        np.testing.assert_allclose(bu,ref.displacement,rtol=1e-8,atol=1e-12);np.testing.assert_allclose(bs,ref.stress,rtol=1e-8,atol=1e-8)
        U,eps,_=matrices(query,cell,mat,True)
        for index in (0,1,2,3):
            ref=source_fields(query,cell,PolynomialStress(cell.center,{(0,0):tensor(np.eye(6)[index])*mat.E}),mat)
            np.testing.assert_allclose(U[:,:,index],ref.displacement,rtol=1e-8,atol=1e-12)
            assert mat.E*np.max(abs(eps[:,:,:,index]-ref.strain))<1e-6
    broken=circle_pieces(.2,.65,2);broken[1][2][0][0]+=.01
    try:MappedCurvedSector(1.,1.3,.2,.65,broken)
    except ValueError:pass
    else:raise AssertionError('Disconnected geometry accepted.')
    output=OUT/'C3/mapped_source_regression.json'
    write(output,dict(status='PASS',exact_subdivision_area_and_moment=True,constant_source_additivity=True,rows=rows,
        scalar_volume_patch_and_batch_oracles=True,source_hash=digest(HERE/'mapped_curved_sources.py'),
        scope='Mapped/composite sector operators only; nonlinear factor studies and P8 acceptance are separate.'))
    print('mapped source volume, patch, additivity, matrix and actual-source regression PASS',flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
