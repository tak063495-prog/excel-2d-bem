"""B2 fixed triangular P1/P2 material-state interpolation, not source-only P2.

State points are strictly interior positive quadrature nodes. Complete physical
polynomials are fitted in a scaled affine chart, then converted to the P2
source module's physical Cartesian coefficients. No history projection occurs.
"""
from dataclasses import dataclass
import copy
import numpy as np
from .plastic_support import PolynomialStress


def triangle_rule(degree):
    if degree==0:return np.array([[1/3]*3]),np.ones(1)
    if degree==1:return np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]]),np.ones(3)/3
    if degree!=2:raise ValueError('Triangular degree0/1/2 required.')
    # Reconstructed from exact barycentric moments through degree four;
    # all weights/nodes are positive. Verified independently by the audit.
    a=.4459484909159646;b=.09157621350977152
    return np.array([[a,a,1-2*a],[a,1-2*a,a],[1-2*a,a,a],[b,b,1-2*b],[b,1-2*b,b],[1-2*b,b,b]]),np.array([.2233815896780104]*3+[.10995174365532293]*3)


@dataclass(frozen=True)
class MaterialLocation:
    """One history location/weight; closed integration support is patch.cell."""
    parent: object
    center: np.ndarray
    measure: float
    @property
    def vertices(self):return self.parent.vertices
    @property
    def scale(self):return self.parent.scale
    @property
    def region(self):return self.parent.region
    @property
    def dimension(self):return self.parent.dimension


class PolynomialPatch:
    def __init__(self,cell,degree):
        if isinstance(degree,(bool,np.bool_)) or not isinstance(degree,(int,np.integer)) or degree not in (0,1,2):raise ValueError('Integer degree0/1/2 required.')
        if cell.dimension!=2 or (degree and len(cell.vertices)!=3):raise ValueError('First B2 higher-order coupling requires triangular2D supports; use an explicit triangular partition.')
        self.cell=cell;self.degree=int(degree);self.exponents=[(0,0)] if degree==0 else [(0,0),(1,0),(0,1)] if degree==1 else [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
        if degree==0:
            self.points=np.array([cell.center]);self.weights=np.array([cell.measure]);self.coefficient_map=np.ones((1,1));self.inverse_frame=np.eye(2);self.condition=1.;self.frame_condition=1.
        else:
            bary,weights=triangle_rule(degree);frame=(cell.vertices[1:]-cell.vertices[0]).T;self.inverse_frame=np.linalg.inv(frame);self.frame_condition=float(np.linalg.cond(frame))
            self.points=cell.vertices[0]+bary[:,1:]@frame.T;self.weights=weights*cell.measure
            local=(self.points-cell.center)@self.inverse_frame.T;V=self._monomials(local);self.condition=float(np.linalg.cond(V))
            if not np.isfinite(self.condition) or self.condition>1e10:raise ValueError('Polynomial material-state Vandermonde is ill-conditioned.')
            T=np.zeros((len(self.exponents),len(self.exponents)));T[0,0]=1.;a,b=self.inverse_frame;T[1,1:3]=a;T[2,1:3]=b
            if degree==2:
                T[3,3:]=[a[0]**2,2*a[0]*a[1],a[1]**2];T[4,3:]=[a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[1]*b[1]];T[5,3:]=[b[0]**2,2*b[0]*b[1],b[1]**2]
            self.coefficient_map=T.T@np.linalg.solve(V,np.eye(len(V)))
        for value in [self.points,self.weights,self.coefficient_map,self.inverse_frame]:value.setflags(write=False)
        if not np.all(self.weights>0) or abs(sum(self.weights)-cell.measure)>1e-12*cell.measure:raise ValueError('Invalid material quadrature weights.')
    def _monomials(self,points):
        return np.array([np.prod(points**np.array(e),axis=1) for e in self.exponents]).T
    def polynomial(self,values):
        values=np.asarray(values,float)
        if values.shape!=(len(self.points),3,3) or not np.isfinite(values).all():raise ValueError('Finite nodal3x3 tensor values required.')
        coefficients=np.einsum('aj,jkl->akl',self.coefficient_map,values)
        return PolynomialStress(self.cell.center,{e:c for e,c in zip(self.exponents,coefficients)})
    def locations(self):return [MaterialLocation(self.cell,p,float(w)) for p,w in zip(self.points,self.weights)]


def triangular_state_model(model,degree):
    """New virgin fixed partition only; never transfers accepted histories."""
    if isinstance(degree,(bool,np.bool_)) or not isinstance(degree,(int,np.integer)) or degree not in (0,1,2):raise ValueError('Integer degree0/1/2 required.')
    result=copy.deepcopy(model)
    if result.get('dimension')!=2:raise ValueError('First B2 model conversion is2D only.')
    for region in result['regions']:
        cells=[]
        for i,spec in enumerate(region.get('plastic_support',[])):
            vertices=spec['vertices'];parts=[vertices] if len(vertices)==3 else [[vertices[j] for j in ids] for ids in [(0,1,2),(0,2,3)]] if len(vertices)==4 else []
            if not parts:raise ValueError('Triangular/quadrilateral2D input supports required.')
            for j,part in enumerate(parts):cells.append(dict(vertices=part,degree=int(degree),id=str(spec.get('id',i))+f'/tri{j}'))
        if cells:region['plastic_support']=cells
    return result
