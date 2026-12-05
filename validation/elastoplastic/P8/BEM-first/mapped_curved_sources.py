"""Piecewise quadratic sectors for separated angular/geometry studies."""
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'source/elastic_bem_unified'))
from elasticbem.meshes import Mesh,geom_line


def cross(a,b):return float(a[0]*b[1]-a[1]*b[0])


def minimum_quadratic(a,b,c):
    values=[a-b+c,a+b+c]
    if a>0 and -1.<-b/(2*a)<1.:values.append(c-b*b/(4*a))
    return min(values)


class MappedCurvedSector:
    def __init__(self,a,b,lo,hi,segments):
        if not np.isfinite([a,b,lo,hi]).all() or not 0<a<b or not 0<=lo<hi<=np.pi/2:
            raise ValueError('Finite positive quarter-annulus coordinates required.')
        if not 1<=len(segments)<=16:raise ValueError('One to sixteen quadratic direction pieces required.')
        self.a=a;self.b=b;self.lo=lo;self.hi=hi;self.direction_segments=[]
        for left,right,controls in segments:
            g=np.array(controls,float,copy=True)
            if g.shape!=(3,2) or not np.isfinite(g).all() or not lo-1e-13<=left<right<=hi+1e-13:
                raise ValueError('Invalid quadratic direction piece.')
            aa=(g[0]+g[2])/2-g[1];bb=(g[2]-g[0])/2;cc=g[1]
            if minimum_quadratic(-cross(aa,bb),2*cross(cc,aa),cross(cc,bb))<=0:
                raise ValueError('Direction mapping folds or has a zero Jacobian.')
            if abs(np.arctan2(g[0,1],g[0,0])-left)>1e-12 or abs(np.arctan2(g[2,1],g[2,0])-right)>1e-12:
                raise ValueError('Piece angles disagree with endpoints.')
            if minimum_quadratic(cross(g[0],aa),cross(g[0],bb),cross(g[0],cc)) < -1e-13 or minimum_quadratic(cross(aa,g[2]),cross(bb,g[2]),cross(cc,g[2])) < -1e-13:
                raise ValueError('Quadratic curve leaves its angular wedge.')
            if self.direction_segments:
                previous=self.direction_segments[-1]
                if abs(previous[1]-left)>1e-13 or np.linalg.norm(previous[2][-1]-g[0])>1e-13:
                    raise ValueError('Disconnected direction pieces.')
            g.setflags(write=False);self.direction_segments.append((float(left),float(right),g))
        if abs(self.direction_segments[0][0]-lo)>1e-13 or abs(self.direction_segments[-1][1]-hi)>1e-13:
            raise ValueError('Direction pieces do not cover the source sector.')
        low=self.direction_segments[0][2][0];high=self.direction_segments[-1][2][-1]
        nodes=[a*low,b*low,b*high,a*high];mapping={tuple(np.round(x,14)):i for i,x in enumerate(nodes)};elements=[]
        def add(points):
            ids=[]
            for point in points:
                key=tuple(np.round(point,14))
                if key not in mapping:mapping[key]=len(nodes);nodes.append(point)
                ids.append(mapping[key])
            elements.append(ids)
        add([a*low,(a+b)/2*low,b*low]);self.outer_edges=[]
        for _,_,g in self.direction_segments:self.outer_edges.append(len(elements));add(b*g)
        add([b*high,(a+b)/2*high,a*high]);self.inner_edges=[]
        for _,_,g in reversed(self.direction_segments):self.inner_edges.append(len(elements));add(a*g[::-1])
        self.vertices=np.array(nodes);self.dimension=2;self.region='curved';self.scale=float(np.ptp(self.vertices,axis=0).max())
        self.mesh=Mesh(self.vertices,elements,2,2);s,w=self.mesh.regular_rule(48);area=0.;moment=np.zeros(2)
        for e in range(self.mesh.ne):
            y,j,n=self.mesh.geometry(e,s);area+=.5*float((w*j)@np.sum(y*n,axis=1));moment+=.5*np.einsum('q,qi,qi->i',w*j,y*y,n)
        self.measure=area;self.center=moment/area
        if area<=0 or not self.mesh.inside(self.center):raise ValueError('Positive area and interior material point required.')
        for value in (self.vertices,self.center):value.setflags(write=False)

    def volume_rule(self,order):
        z,w=leggauss(order);r=self.a+(self.b-self.a)*(z+1)/2;wr=w*(self.b-self.a)/2;N,D=geom_line(z[:,None],2)
        points=[];weights=[]
        for _,_,controls in self.direction_segments:
            g=N@controls;dg=D@controls;det=g[:,0]*dg[:,1]-g[:,1]*dg[:,0]
            if min(det)<=0:raise ValueError('Nonpositive volume Jacobian.')
            points.append((r[:,None,None]*g[None]).reshape(-1,2));weights.append((wr[:,None]*w[None,:]*r[:,None]*det[None,:]).ravel())
        return np.concatenate(points),np.concatenate(weights)

    def radial_coordinates(self,points):
        points=np.asarray(points,float);radius=np.linalg.norm(points,axis=1);theta=np.arctan2(points[:,1],points[:,0]);rho=np.full(len(points),np.nan)
        angular=1e-10*self.scale/np.maximum(radius,1e-300)
        for i in np.flatnonzero((radius>0)&(theta>=self.lo-angular)&(theta<=self.hi+angular)):
            direction=points[i]/radius[i]
            segment=next((v for v in self.direction_segments if v[0]-angular[i]<=theta[i]<=v[1]+angular[i]),None)
            if segment is None:continue
            left,right,controls=segment
            if abs(theta[i]-left)<=angular[i]:s=-1.
            elif abs(theta[i]-right)<=angular[i]:s=1.
            else:
                def value(t):return cross(geom_line(np.array([[t]]),2)[0][0]@controls,direction)
                s=brentq(value,-1.,1.,xtol=1e-14)
            g=geom_line(np.array([[s]]),2)[0][0]@controls;rho[i]=radius[i]/np.linalg.norm(g)
        return rho

    def contains(self,points):
        points=np.asarray(points,float);rho=self.radial_coordinates(points);r=np.linalg.norm(points,axis=1);angle=np.arctan2(points[:,1],points[:,0]);tol=1e-10*self.scale
        angular=tol/np.maximum(r,1e-300);finite=np.isfinite(rho)
        on_radial=finite&((abs(rho-self.a)<tol)|(abs(rho-self.b)<tol))
        on_ray=finite&(rho>=self.a)&(rho<=self.b)&((abs(angle-self.lo)<=angular)|(abs(angle-self.hi)<=angular))
        if np.any(on_radial|on_ray):raise ValueError('Specify a side for a source-interface stress.')
        return finite&(rho>self.a)&(rho<self.b)&(angle>self.lo)&(angle<self.hi)


def load_sector(spec):
    if 'direction_segments' in spec:return MappedCurvedSector(*spec['curved_sector'],spec['direction_segments'])
    from verify_curved_sources import CurvedSector
    return CurvedSector(*spec['curved_sector'])
