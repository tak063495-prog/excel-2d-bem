"""Independent target batching of the existing normal-pressure correction."""
import numpy as np
from curved_pressure_control import correction
from cylinder_geometry_audit import group,OUT
from elasticbem.material import kernels


def evaluate(points,mesh,mat,nodal,interior=False,pressure=5.):
    points=np.asarray(points,float)
    if points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all():raise ValueError('Finite 2D points required.')
    if mat.dimension!=2 or mat.state!='plane_strain':raise ValueError('Initial batch correction requires plane strain.')
    size=6 if interior else 2;result=np.zeros((len(points),size));previous=result.copy()
    streak=np.zeros(len(points),int);done=np.zeros(len(points),bool)
    elements=[e for e in range(mesh.ne) if group(mesh,e)=='inner']
    for level,order in enumerate((12,20,32,48,72,112,128)):
        ids=np.flatnonzero(~done)
        if not len(ids):break
        s,w=mesh.regular_rule(order);value=np.zeros((len(ids),size));x=points[ids]
        for e in elements:
            y,j,n=mesh.geometry(e,s);delta=-pressure*n-mesh.shape(s)@nodal[e*3:(e+1)*3]
            U,_=kernels(x,y,mat,traction=False);value[:,:2]+=np.einsum('q,nqij,qj->ni',w*j,U,delta)
            if interior:
                r=y[None]-x[:,None];length=np.linalg.norm(r,axis=2);h=r/length[:,:,None];I=np.eye(2)
                for axis in range(2):
                    d=(3-4*mat.nu)*I[None,None]*h[:,:,axis,None,None]
                    d-=np.einsum('i,nqj->nqij',I[:,axis],h)+np.einsum('nqi,j->nqij',h,I[:,axis])
                    d+=2*h[:,:,:,None]*h[:,:,None,:]*h[:,:,axis,None,None]
                    d/=8*np.pi*mat.mu*(1-mat.nu)*length[:,:,None,None]
                    value[:,2+axis::2]+=np.einsum('q,nqij,qj->ni',w*j,d,delta)
        if level:
            good=np.isfinite(value).all(axis=1)&(np.linalg.norm(value-previous[ids],axis=1)<=1e-16+1e-12*np.linalg.norm(value,axis=1))
            streak[ids]=np.where(good,streak[ids]+1,0);done[ids[streak[ids]>=2]]=True
        previous[ids]=value;result[ids]=value
    remaining=np.flatnonzero(~done)
    for i in remaining:result[i]=correction(mesh,mat,points[i],nodal,interior,pressure=pressure)[0]
    if not np.isfinite(result).all():raise ValueError('Batched pressure correction unresolved.')
    return result,dict(two_changes_required=True,absolute_control=1e-16,relative_control=1e-12,scalar_fallbacks=len(remaining))


def verify():
    from relocate_case3 import read,write
    from elasticbem.meshes import Mesh
    from elasticbem.material import Material
    folder=OUT/'C2/quadratic_exact_pressure_a40_axis0.02_p1';spec=read(folder/'input.json')['regions'][0]
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);m=spec['material'];mat=Material(m['E'],m['nu'],2,'plane_strain')
    nodal=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        if bc['type']==['t','t']:
            for e in bc['elements']:nodal[3*e:3*(e+1)]=bc['values']
    old=read(folder/'field_samples.json');ids=[0,12,24,25,40,59];points=np.array(old['points'])[ids]
    rows=[]
    for pressure in (1.,10.):
        scaled=nodal*pressure
        for interior,queries in ((False,mesh.x[np.linspace(0,len(mesh.x)-1,8,dtype=int)]),(True,points)):
            batch,report=evaluate(queries,mesh,mat,scaled,interior,pressure)
            scalar=np.array([correction(mesh,mat,x,scaled,interior,pressure=pressure)[0] for x in queries])
            np.testing.assert_allclose(batch,scalar,atol=2e-14,rtol=1e-9)
            rows.append(dict(pressure=pressure,interior=interior,maximum_difference=float(abs(batch-scalar).max()),quadrature=report))
    write(OUT/'C2/pressure_batch_regression.json',dict(status='PASS',rows=rows,scope='Same pressure density and independent adaptive scalar correction, including near-boundary and boundary queries.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
