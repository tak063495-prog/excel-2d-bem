"""Convex closed support cells and symmetric degree-0/1/2 eigenstress fields.

These are internal material-state supports, not an outer-boundary-only model.
Coordinates and polynomial centers are absolute; evaluation uses differences.
"""
from itertools import product
import math
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, QhullError
from .meshes import Mesh


class SupportCell:
    def __init__(self,vertices,region='material'):
        v=np.array(vertices,dtype=float,copy=True)
        if v.ndim!=2 or v.shape[1] not in (2,3) or not np.isfinite(v).all():
            raise ValueError('Finite support vertices in dimension 2 or 3 required.')
        d=v.shape[1]; count=len(v)
        if count not in ((3,4) if d==2 else (4,8)):
            raise ValueError('Supports are triangles/quadrilaterals or tetrahedra/convex hexahedra.')
        relative=v-v[0]
        scale=float(np.ptp(v,axis=0).max())
        if scale<=0: raise ValueError('Degenerate support cell.')
        if d==2:
            edges=np.roll(relative,-1,axis=0)-relative
            cross=edges[:,0]*np.roll(edges,-1,axis=0)[:,1]-edges[:,1]*np.roll(edges,-1,axis=0)[:,0]
            if np.any(cross<=1e-14*scale**2): raise ValueError('Support polygon must be strictly convex and counterclockwise.')
            elements=[[i,(i+1)%count] for i in range(count)]
        try: hull=ConvexHull(relative)
        except QhullError as exc: raise ValueError('Degenerate support hull.') from exc
        if len(hull.vertices)!=count or hull.volume<=1e-14*scale**d:
            raise ValueError('All support vertices must form a nondegenerate convex cell.')
        if d==3:
            center=relative.mean(axis=0); elements=[]
            for triangle in hull.simplices:
                ids=triangle.copy(); p=relative[ids]
                if np.cross(p[1]-p[0],p[2]-p[0])@(p.mean(axis=0)-center)<0: ids=ids[[0,2,1]]
                elements.append(ids.tolist())
        self.vertices=v; self.dimension=d; self.region=region; self.scale=scale
        self.equations=hull.equations.copy(); self.measure=float(hull.volume)
        self.center=v[0]+relative.mean(axis=0)
        self.mesh=Mesh(v,elements,d,0,dict(boundary_order=24,self_order=24))
        self.vertices.setflags(write=False); self.center.setflags(write=False)


class PolynomialStress:
    """P=C:epsilon_p; coefficient[exponents] multiplies (x-center)**exponents.

    Coefficients are full symmetric 3x3 tensors in kPa/m**degree. Plane-stress
    condensation is explicit in effective(), rather than reusing effective_nu
    for an uncondensed plastic source.
    """
    def __init__(self,center,coefficients):
        self.center=np.array(center,dtype=float,copy=True)
        if self.center.shape not in ((2,),(3,)) or not np.isfinite(self.center).all():
            raise ValueError('Finite polynomial center required.')
        self.dimension=len(self.center); self.coefficients={}
        if not coefficients: raise ValueError('At least one eigenstress coefficient required.')
        for exponent,value in coefficients.items():
            exponent=tuple(exponent); value=np.array(value,dtype=float,copy=True)
            if len(exponent)!=self.dimension or any(not isinstance(n,(int,np.integer)) or n<0 for n in exponent) or sum(exponent)>2:
                raise ValueError('Polynomial exponents must have total degree at most two.')
            if value.shape!=(3,3) or not np.isfinite(value).all() or not np.allclose(value,value.T,rtol=1e-13,atol=1e-13):
                raise ValueError('Finite symmetric 3x3 eigenstress coefficients required.')
            value=(value+value.T)/2; value.setflags(write=False)
            self.coefficients[exponent]=value
        self.degree=max(map(sum,self.coefficients)); self.center.setflags(write=False)

    def evaluate(self,points,origin=None,derivative=None):
        points=np.asarray(points)
        if points.ndim!=2 or points.shape[1]!=self.dimension: raise ValueError('Polynomial points must match dimension.')
        # Avoid forming absolute integration coordinates before subtracting center.
        delta=points-self.center if origin is None else points+(np.asarray(origin)-self.center)
        derivative=(0,)*self.dimension if derivative is None else tuple(derivative)
        if len(derivative)!=self.dimension or any(not isinstance(n,(int,np.integer)) or n<0 for n in derivative):
            raise ValueError('Derivative orders must be nonnegative integers matching dimension.')
        out=np.zeros((len(points),3,3),dtype=np.result_type(delta,float))
        for exponents,value in self.coefficients.items():
            if any(a<b for a,b in zip(exponents,derivative)): continue
            term=np.ones(len(points),dtype=out.dtype)
            for axis,(a,b) in enumerate(zip(exponents,derivative)):
                term*=math.factorial(a)/math.factorial(a-b)*delta[:,axis]**(a-b)
            out+=term[:,None,None]*value
        return out

    def effective(self,mat):
        if mat.dimension!=self.dimension: raise ValueError('Polynomial/material dimensions must match.')
        if self.dimension==3: return self
        coefficients={}
        for key,value in self.coefficients.items():
            if np.any(value[:2,2]!=0): raise ValueError('Out-of-plane plastic shear requires an antiplane model.')
            v=value.copy()
            if mat.state=='plane_stress':
                v[:2,:2]-=mat.nu/(1-mat.nu)*v[2,2]*np.eye(2)
                v[2,2]=0.
            coefficients[key]=v
        return PolynomialStress(self.center,coefficients)

    def recentered(self,center):
        """Translate the polynomial basis exactly through the binomial formula."""
        center=np.asarray(center,float)
        if center.shape!=self.center.shape or not np.isfinite(center).all():
            raise ValueError('Finite new center must match polynomial dimension.')
        shift=center-self.center; coefficients={}
        for powers,value in self.coefficients.items():
            for target in product(*(range(n+1) for n in powers)):
                factor=math.prod(math.comb(a,b)*shift[j]**(a-b) for j,(a,b) in enumerate(zip(powers,target)))
                coefficients[target]=coefficients.get(target,np.zeros((3,3)))+factor*value
        return PolynomialStress(center,coefficients)

    def divergence(self,points,origin=None,axis_derivative=None):
        d=self.dimension; out=np.zeros((len(points),d))
        for axis in range(d):
            derivative=np.zeros(d,dtype=int); derivative[axis]+=1
            if axis_derivative is not None: derivative[axis_derivative]+=1
            out+=self.evaluate(points,origin,derivative)[:,:d,axis]
        return out


def validate_supports(cells):
    """Reject overlapping convex cells, allowing shared faces/edges.

    A small LP maximizes a common interior-ball radius in normalized geometry.
    The 1e-10 geometry tolerance is numerical, not a plastic-yield tolerance.
    """
    cells=list(cells)
    if not cells: return
    d=cells[0].dimension
    if any(c.dimension!=d or c.region!=cells[0].region for c in cells):
        raise ValueError('One dimension and one material region per support collection required.')
    for i,a in enumerate(cells):
        for b in cells[i+1:]:
            if np.any(np.minimum(a.vertices.max(axis=0),b.vertices.max(axis=0))<np.maximum(a.vertices.min(axis=0),b.vertices.min(axis=0))): continue
            scale=max(a.scale,b.scale); normals=[]; bounds=[]
            for c in [a,b]:
                normals.extend(c.equations[:,:d])
                bounds.extend(-(c.equations[:,:d]@(a.vertices[0]-c.vertices[0])+c.equations[:,d])/scale)
            result=linprog([0.]*d+[-1.],A_ub=np.c_[normals,np.ones(len(normals))],b_ub=bounds,
                           bounds=[(None,None)]*(d+1),method='highs',
                           options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
            if not result.success: raise ValueError('Support overlap could not be certified.')
            if result.x[-1]>1e-10: raise ValueError('Plastic support cells must not overlap.')
