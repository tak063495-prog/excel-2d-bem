"""Quadratic curved support boundary integrals against volume and patch oracles."""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from cylinder_geometry_audit import OUT
from relocate_case3 import write
from elasticbem.meshes import Mesh,geom_line
from elasticbem.material import Material,kernels,gradients
from elasticbem.plastic_support import PolynomialStress
from elasticbem.plastic_integrals import source_fields


class CurvedSector:
    def __init__(self,a,b,lo,hi):
        if not np.isfinite([a,b,lo,hi]).all() or not 0<a<b or not 0<=lo<hi<=np.pi/2:
            raise ValueError('Positive radial interval and quarter-circle angular interval required.')
        self.a=a;self.b=b;self.lo=lo;self.hi=hi
        directions=np.array([[np.cos(t),np.sin(t)] for t in (lo,(lo+hi)/2,hi)])
        self.direction_controls=directions
        corners=np.array([a*directions[0],b*directions[0],b*directions[2],a*directions[2]])
        mids=np.array([(a+b)/2*directions[0],b*directions[1],(a+b)/2*directions[2],a*directions[1]])
        self.vertices=np.r_[corners,mids];self.dimension=2;self.region='curved';self.scale=float(np.ptp(self.vertices,axis=0).max())
        self.mesh=Mesh(self.vertices,[[0,4,1],[1,5,2],[2,6,3],[3,7,0]],2,2)
        s,w=self.mesh.regular_rule(48);area=0.;moment=np.zeros(2)
        for e in range(4):
            y,j,n=self.mesh.geometry(e,s);area+=.5*float((w*j)@np.sum(y*n,axis=1))
            moment+=.5*np.einsum('q,qi,qi->i',w*j,y*y,n)
        self.measure=area;self.center=moment/area
        if not self.mesh.inside(self.center):raise ValueError('Curved state point is outside the cell.')
        for value in (self.vertices,self.center,self.direction_controls):value.setflags(write=False)

    def volume_rule(self,order):
        z,w=leggauss(order);r=self.a+(self.b-self.a)*(z+1)/2;wr=w*(self.b-self.a)/2
        N,D=geom_line(z[:,None],2);g=N@self.direction_controls;dg=D@self.direction_controls
        det=g[:,0]*dg[:,1]-g[:,1]*dg[:,0]
        if min(det)<=0:raise ValueError('Nonpositive curved volume Jacobian.')
        points=(r[:,None,None]*g[None]).reshape(-1,2)
        weights=(wr[:,None]*w[None,:]*r[:,None]*det[None,:]).ravel()
        return points,weights


def volume_u(point,cell,P,mat,order):
    y,w=cell.volume_rule(order);n=np.zeros_like(y)
    dU,_=gradients(point,y,n,mat,traction=False)
    return -np.einsum('q,qikl,qkl->i',w,dU,P.evaluate(y)[:,:2,:2])


def boundary_representation(point,cell,mat,degree):
    s,w=cell.mesh.regular_rule(96);value=np.zeros(2)
    for e in range(4):
        y,j,n=cell.mesh.geometry(e,s);_,D=kernels(point[None],y,mat)
        T=np.einsum('qijk,qk->qij',D[0],n)
        displacement=np.c_[.0002*y[:,0]**(degree+1),-.0001*y[:,1]**(degree+1)]
        value-=np.einsum('q,qij,qj->i',w*j,T,displacement)
    return value


def main():
    (OUT/'C3').mkdir(parents=True,exist_ok=True)
    cell=CurvedSector(1.,1.3,.2,.65);mat=Material(30000.,.3,2,'plane_strain')
    y,w=cell.volume_rule(48);np.testing.assert_allclose(sum(w),cell.measure,rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose((w@y)/sum(w),cell.center,rtol=1e-12,atol=1e-13)
    exterior=np.array([1.7,.1]);rows=[]
    for degree in (0,1,2):
        coefficients={}
        for exponent,eps in [((degree,0),np.diag([.0002*(degree+1),0.])),((0,degree),np.diag([0.,-.0001*(degree+1)]))]:
            coefficients[exponent]=coefficients.get(exponent,np.zeros((3,3)))+mat.stress(eps)
        P=PolynomialStress([0.,0.],coefficients)
        result=source_fields(np.array([cell.center,exterior]),cell,P,mat)
        coarse=volume_u(exterior,cell,P,mat,24);fine=volume_u(exterior,cell,P,mat,48)
        np.testing.assert_allclose(coarse,fine,atol=1e-13,rtol=1e-10)
        np.testing.assert_allclose(result.displacement[1],fine,atol=1e-12,rtol=1e-9)
        h=1e-5;x=cell.center
        v=boundary_representation(x,cell,mat,degree)
        grad=np.column_stack([(boundary_representation(x+h*np.eye(2)[j],cell,mat,degree)-boundary_representation(x-h*np.eye(2)[j],cell,mat,degree))/(2*h) for j in range(2)])
        total_grad=grad+result.gradient[0]
        stress=mat.stress((total_grad+total_grad.T)/2)-P.evaluate(x[None])[0]
        expected=np.array([.0002*x[0]**(degree+1),-.0001*x[1]**(degree+1)])
        displacement_error=float(np.linalg.norm(v+result.displacement[0]-expected));stress_error=float(np.linalg.norm(stress))
        assert displacement_error<1e-9 and stress_error<1e-8,(degree,displacement_error,stress_error)
        rows.append(dict(degree=degree,exterior_volume_difference=float(np.linalg.norm(result.displacement[1]-fine)),
                    patch_displacement_error=displacement_error,patch_stress_error_kPa=stress_error,source_reports=result.reports))
    partition=[]
    for n in (16,32,40):
        area=0.
        for lo,hi in zip(np.linspace(0,math.pi/2,n+1)[:-1],np.linspace(0,math.pi/2,n+1)[1:]):
            for a,b in ((1.,1.5),(1.5,2.)):
                part=CurvedSector(a,b,lo,hi);area+=part.measure
        # Quadratic arcs have a separately quantified geometric error.
        partition.append(dict(angular=n,cells=2*n,area=area,true_circle_area_error=abs(area-3*math.pi/4)/(3*math.pi/4)))
    write(OUT/'C3/source_regression.json',dict(status='PASS_CURVED_SOURCE_PROTOTYPE',cell_area=cell.measure,
        centroid=cell.center.tolist(),manufactured=rows,partitions=partition,
        scope='Existing boundary-integral source routines on quadratic curved cells, with independent volume and compatible-strain patch oracles. Nonlinear curved-support factory and adaptive remapping remain pending.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
