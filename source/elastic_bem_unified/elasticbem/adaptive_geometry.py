"""P6 closed-cell subdivision and exact polygon partition checks.

Subdivision retains a central child containing the original material point.
Polygon containment uses clipped areas, not only vertex/center samples.
"""
from itertools import product
import numpy as np
from .plastic_support import SupportCell,validate_supports


def cross(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]


def area(vertices):
    v=np.asarray(vertices,float);p=v-v[0]
    return float(np.sum(cross(p,np.roll(p,-1,axis=0)))/2)


def _valid_polygon(vertices):
    v=np.asarray(vertices,float)
    if v.ndim!=2 or v.shape[1]!=2 or len(v)<3 or not np.isfinite(v).all():
        raise ValueError('Finite polygon with at least three 2D vertices required.')
    if area(v)<=0:raise ValueError('Positive CCW polygon required.')
    p=v-v[0];scale=np.ptp(p,axis=0).max();tol=1e-12*scale**2
    for i in range(len(p)):
        a,b=p[i],p[(i+1)%len(p)]
        if np.linalg.norm(b-a)<=1e-14*scale:raise ValueError('Duplicate polygon vertices.')
        for j in range(i+2,len(p)):
            if (j+1)%len(p)==i:continue
            c,d=p[j],p[(j+1)%len(p)]
            if np.any(np.maximum(np.minimum(a,b),np.minimum(c,d))>np.minimum(np.maximum(a,b),np.maximum(c,d))+1e-12*scale):continue
            u,w=cross(b-a,c-a),cross(b-a,d-a);s,t=cross(d-c,a-c),cross(d-c,b-c)
            if min(u,w)<=tol and max(u,w)>=-tol and min(s,t)<=tol and max(s,t)>=-tol:
                raise ValueError('Polygon host must be simple, without nonadjacent edge contacts.')
    return v


def boundary_polygon(mesh):
    if mesh.dimension!=2:raise ValueError('Polygon host requires dimension 2.')
    ends=mesh.elements[:,[0,-1]];following={int(a):int(b) for a,b in ends};vertices=[];index=int(ends[0,0])
    for _ in ends:vertices.append(mesh.vertices[index]);index=following[index]
    v=np.array(vertices);origin=v[0].copy();scale=mesh.scale
    if mesh.order==2:
        for curve in mesh.curves:
            if np.linalg.norm(curve[1]-(curve[0]+curve[2])/2)>1e-12*scale:
                raise ValueError('P6 polygon hosts use straight segments with quadratic field interpolation.')
    # Remove only redundant, forward collinear subdivision vertices.
    while len(v)>3:
        p=v-origin;before=p-np.roll(p,1,axis=0);after=np.roll(p,-1,axis=0)-p
        redundant=(abs(cross(before,after))<=1e-12*scale**2)&(np.sum(before*after,axis=1)>0)
        if not np.any(redundant):break
        keep=np.ones(len(v),bool);keep[np.flatnonzero(redundant)[0]]=False;v=v[keep]
    return _valid_polygon(v)


def triangulate_polygon(vertices):
    v=_valid_polygon(vertices);local=v-v[0];scale=np.ptp(local,axis=0).max();tol=1e-13*scale**2
    remaining=list(range(len(v)));triangles=[]
    while len(remaining)>3:
        for k,b in enumerate(remaining):
            a=remaining[k-1];c=remaining[(k+1)%len(remaining)];p=local[[a,b,c]]
            if cross(p[1]-p[0],p[2]-p[1])<=tol:continue
            others=[i for i in remaining if i not in (a,b,c)]
            if any(all(cross(q-p0,local[i]-p0)>=-tol for p0,q in zip(p,np.roll(p,-1,axis=0))) for i in others):continue
            triangles.append(v[[a,b,c]]);remaining.pop(k);break
        else:raise ValueError('Polygon triangulation failed; degenerate or nonsimple host.')
    triangles.append(v[remaining]);return triangles


def _clip(subject,triangle):
    polygon=[q.copy() for q in subject]
    for a,b in zip(triangle,np.roll(triangle,-1,axis=0)):
        if not polygon:break
        result=[]
        for p,q in zip(polygon,polygon[1:]+polygon[:1]):
            sp,sq=cross(b-a,p-a),cross(b-a,q-a)
            if sp>=0:result.append(p)
            if (sp>=0)!=(sq>=0):result.append(p+(q-p)*sp/(sp-sq))
        polygon=result
    return np.asarray(polygon).reshape(-1,2)


def validate_polygon_partition(polygon,cells):
    polygon=np.asarray(polygon,float);cells=list(cells);origin=polygon[0]
    triangles=[t-origin for t in triangulate_polygon(polygon)]
    scale=np.ptp(polygon,axis=0).max();host=area(polygon)
    for cell in cells:
        if cell.dimension!=2:raise ValueError('Polygon support dimension mismatch.')
        inside=0.
        for triangle in triangles:
            intersection=_clip(cell.vertices-origin,triangle)
            if len(intersection)>=3:inside+=abs(area(intersection))
        tolerance=1e-10*cell.measure+128*np.finfo(float).eps*scale**2
        if abs(inside-cell.measure)>tolerance:raise ValueError('Support crosses the nonconvex host boundary.')
    validate_supports(cells)
    if abs(sum(c.measure for c in cells)-host)>1e-10*max(host,scale**2):
        raise ValueError('Support partition must cover the entire MC polygon.')
    return dict(area=host,cells=len(cells),contained=True,nonoverlapping=True)


def bilinear(vertices,s,t):
    return np.array([(1-s)*(1-t),(1+s)*(1-t),(1+s)*(1+t),(1-s)*(1+t)])@np.asarray(vertices)/4


def refine_cell(cell,axis=None):
    v=cell.vertices;d=cell.dimension;children=[]
    if d==2 and len(v)==3:
        a,b,c=v;ab=(a+b)/2;bc=(b+c)/2;ca=(c+a)/2
        vertices=[[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]]
    elif d==2:
        if axis not in (None,0,1):raise ValueError('Invalid 2D refinement axis.')
        s=[-1.,-1/3,1/3,1.] if axis in (None,0) else [-1.,1.]
        t=[-1.,-1/3,1/3,1.] if axis in (None,1) else [-1.,1.]
        vertices=[[bilinear(v,a,c),bilinear(v,b,c),bilinear(v,b,e),bilinear(v,a,e)] for a,b in zip(s,s[1:]) for c,e in zip(t,t[1:])]
    else:
        lower=v.min(axis=0);upper=v.max(axis=0)
        box=len(v)==8 and all(np.min(abs(v[:,j,None]-np.array([lower[j],upper[j]])[None]),axis=1).max()<=1e-12*cell.scale for j in range(3))
        if box:
            if axis not in (None,0,1,2):raise ValueError('Invalid 3D refinement axis.')
            cuts=[np.linspace(lower[j],upper[j],4) if axis is None or axis==j else np.array([lower[j],upper[j]]) for j in range(3)]
            vertices=[]
            for ids in product(*[range(len(c)-1) for c in cuts]):
                vertices.append([[cuts[j][ids[j]+side[j]] for j in range(3)] for side in product((0,1),repeat=3)])
        else:
            if axis is not None:raise ValueError('Anisotropic 3D refinement requires an axis-aligned box.')
            center=cell.center;inner=center+.5*(v-center);vertices=[inner]
            for ids in cell.mesh.elements:
                a,b,c=v[ids];A,B,C=inner[ids]
                vertices.extend([[a,b,c,A],[b,c,A,B],[c,A,B,C]])
    children=[SupportCell(points,cell.region) for points in vertices]
    validate_supports(children)
    if abs(sum(c.measure for c in children)-cell.measure)>1e-10*cell.measure:raise ValueError('Refinement volume mismatch.')
    if min(np.linalg.norm(c.center-cell.center) for c in children)>1e-10*cell.scale:
        raise ValueError('Refinement must preserve the old central material point.')
    return children
