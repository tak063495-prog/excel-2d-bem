"""Independent quadratic tetrahedral linear-elastic reference, NumPy/SciPy only.

This file is validation-only. It does not import BEM kernels, source maps,
material implementation or constitutive routines. Geometry is affine; all
quadrature and elasticity tensors below are assembled independently.
"""
import itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

EDGES=((0,1),(1,2),(2,0),(0,3),(1,3),(2,3))


def refine(nodes,tets):
    vertices=np.asarray(nodes,float).tolist();lookup={};children=[]
    def midpoint(a,b):
        key=tuple(sorted((a,b)))
        if key not in lookup:lookup[key]=len(vertices);vertices.append(((np.array(vertices[a])+vertices[b])/2).tolist())
        return lookup[key]
    for ids in tets:
        a,b,c,d=ids;ab,bc,ca,ad,bd,cd=[midpoint(ids[i],ids[j]) for i,j in EDGES]
        children.extend([[a,ab,ca,ad],[b,ab,bc,bd],[c,ca,bc,cd],[d,ad,bd,cd],
                         [ab,cd,ca,ad],[ab,cd,ad,bd],[ab,cd,bd,bc],[ab,cd,bc,ca]])
    return np.array(vertices),np.array(children,int)


def quadratic_nodes(nodes,tets):
    vertices=np.asarray(nodes,float).tolist();lookup={};elements=[]
    for ids in tets:
        mids=[]
        for i,j in EDGES:
            key=tuple(sorted((int(ids[i]),int(ids[j]))))
            if key not in lookup:lookup[key]=len(vertices);vertices.append(((np.array(vertices[key[0]])+vertices[key[1]])/2).tolist())
            mids.append(lookup[key])
        elements.append(list(ids)+mids)
    return np.array(vertices),np.array(elements,int)


def stiffness(nodes,tets,E,nu):
    vertices,elements=quadratic_nodes(nodes,tets);lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
    D=np.zeros((6,6));D[:3,:3]=lam;D[np.arange(3),np.arange(3)]+=2*mu;D[3:,3:]=np.eye(3)*mu
    a=(5+3*np.sqrt(5))/20;b=(5-np.sqrt(5))/20;quadrature=np.array([[a if i==j else b for i in range(4)] for j in range(4)])
    rows=[];columns=[];data=[];volume=0.
    for ids in elements:
        corners=vertices[ids[:4]];V=abs(np.linalg.det((corners[1:]-corners[0]).T))/6
        if V<=0:raise ValueError('Nondegenerate tetrahedra required.')
        grad=np.linalg.inv(np.c_[np.ones(4),corners])[1:].T;Ke=np.zeros((30,30));volume+=V
        for q in quadrature:
            derivatives=np.vstack([(4*q[i]-1)*grad[i] for i in range(4)]+[4*(q[i]*grad[j]+q[j]*grad[i]) for i,j in EDGES]);B=np.zeros((6,30))
            B[0,0::3]=derivatives[:,0];B[1,1::3]=derivatives[:,1];B[2,2::3]=derivatives[:,2]
            B[3,0::3]=derivatives[:,1];B[3,1::3]=derivatives[:,0];B[4,1::3]=derivatives[:,2];B[4,2::3]=derivatives[:,1];B[5,0::3]=derivatives[:,2];B[5,2::3]=derivatives[:,0]
            Ke+=V/4*(B.T@D@B)
        dofs=(ids[:,None]*3+np.arange(3)).ravel();rows.extend(np.repeat(dofs,30));columns.extend(np.tile(dofs,30));data.extend(Ke.ravel())
    K=coo_matrix((data,(rows,columns)),shape=(3*len(vertices),)*2).tocsr()
    return vertices,elements,K,volume


def solve(K,constraints):
    prescribed=np.array(sorted(constraints),int);free=np.setdiff1d(np.arange(K.shape[0]),prescribed);u=np.zeros(K.shape[0]);u[prescribed]=[constraints[i] for i in prescribed]
    u[free]=spsolve(K[free][:,free],-K[free][:,prescribed]@u[prescribed]);reaction=K@u
    residual=float(np.linalg.norm(reaction[free])/max(np.linalg.norm(reaction),1e-12))
    if not np.isfinite(u).all() or residual>1e-9:raise RuntimeError('Independent FEM free-node equilibrium failed.')
    return u,reaction,residual


def boundary_constraints(vertices,model):
    r=model['regions'][0];geometry=np.array(r['vertices']);constraints={};punch=set();scale=np.ptp(geometry,axis=0).max();tol=1e-10*scale
    for bc in r['boundary_conditions']:
        for e in bc['elements']:
            a,b,c=geometry[np.array(r['elements'][e])[:3]];v=b-a;w=c-a;n=np.cross(v,w);n/=np.linalg.norm(n);delta=vertices-a
            uv=delta@np.c_[v,w]@np.linalg.inv(np.array([[v@v,v@w],[v@w,w@w]]));on=(abs(delta@n)<tol)&(uv.min(axis=1)>=-1e-10)&(uv.sum(axis=1)<=1+1e-10)
            for i in np.flatnonzero(on):
                for j,kind in enumerate(bc['type']):
                    if kind!='u':continue
                    index=int(3*i+j);value=float(bc['values'][j])
                    if index in constraints and abs(constraints[index]-value)>1e-12:raise ValueError('Conflicting reference FEM Dirichlet values.')
                    constraints[index]=value
                    if j==2 and value<0:punch.add(index)
    return constraints,punch


def affine_patch_test():
    nodes=np.array(list(itertools.product([0.,1.],repeat=3)));lookup={tuple(p):i for i,p in enumerate(nodes)};tets=[]
    for permutation in itertools.permutations(range(3)):
        p=np.zeros(3);ids=[lookup[tuple(p)]]
        for axis in permutation:p=p.copy();p[axis]=1.;ids.append(lookup[tuple(p)])
        tets.append(ids)
    vertices,elements,K,volume=stiffness(nodes,np.array(tets),30000.,.3);strain=np.array([[.001,.0003,-.0002],[.0003,-.002,.0001],[-.0002,.0001,.0004]])
    expected=vertices@strain.T;boundary=np.any((abs(vertices)<1e-12)|(abs(vertices-1)<1e-12),axis=1);constraints={3*i+j:expected[i,j] for i in np.flatnonzero(boundary) for j in range(3)}
    u,reaction,residual=solve(K,constraints);error=float(np.max(abs(u.reshape(-1,3)-expected)));lam=30000*.3/(1.3*.4);mu=30000/2.6;stress=lam*np.trace(strain)*np.eye(3)+2*mu*strain;energy=.5*float(u@(K@u));exact=.5*volume*float(np.sum(stress*strain))
    if error>1e-12 or abs(energy-exact)>1e-10*exact:raise AssertionError((error,energy,exact))
    return dict(maximum_displacement_error=error,energy=energy,exact_energy=exact,free_residual=residual,volume=volume)

def graded_foundation_mesh(reference,edge_levels=8,angular_subdivisions=2):
    """Conforming graded prisms on exactly the original faceted domain.

    Refinement clusters at the punch edge/top. It does not replace polygonal
    arcs with circles or modify the BEM boundary conditions.
    """
    n=reference['angular'];a=reference['radius'];R=reference['outer'];H=reference['depth'];angles=np.linspace(0,np.pi/2,n+1);corners=np.c_[np.cos(angles),np.sin(angles)];corners[0]=[1.,0.];corners[-1]=[0.,1.]
    directions=[]
    for i in range(n):
        for j in range(angular_subdivisions):directions.append(corners[i]+j/angular_subdivisions*(corners[i+1]-corners[i]))
    directions.append(corners[-1]);directions=np.array(directions);m=len(directions)-1
    radii=sorted(set([0.,a,R]+[a*(1-2.**(-k)) for k in range(1,edge_levels+1)]+[a*(1+2.**(-k)) for k in range(edge_levels,0,-1)]+[r for r in [2*a,3*a,4*a,6*a] if r<R]))
    section=np.r_[[[0.,0.]],np.vstack([r*directions for r in radii[1:]])];triangles=[]
    for i in range(m):triangles.append([0,1+i,2+i])
    for ring in range(len(radii)-2):
        for i in range(m):
            x=1+ring*(m+1)+i;y=x+(m+1);triangles.extend([[x,y,y+1],[x,y+1,x+1]])
    z=sorted(set([-H,0.]+[-H*2.**(-k) for k in range(1,edge_levels+1)]));count=len(section);nodes=np.array([[x,y,h] for h in z for x,y in section]);tets=[]
    for layer in range(len(z)-1):
        for ids in triangles:
            a,b,c=sorted(ids);a+=layer*count;b+=layer*count;c+=layer*count;A=a+count;B=b+count;C=c+count;tets.extend([[a,b,c,C],[a,b,B,C],[a,A,B,C]])
    return nodes,np.array(tets,int)
