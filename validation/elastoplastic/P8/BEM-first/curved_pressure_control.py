"""Elastic curved-boundary control with pointwise normal pressure correction.

Known nodal pressure is corrected by an independently integrated single-layer
density. The same correction enters boundary RHS, interior gradients and force.
Plastic supports and FMM integration are outside this experimental control.
"""
import argparse
import time
import numpy as np
from scipy.integrate import quad_vec
from scipy.sparse.linalg import gmres,LinearOperator
from threadpoolctl import threadpool_limits
from cylinder_geometry_audit import OUT,group,integrate_boundary
from relocate_case3 import write
from elasticbem.benchmarks import cylinder_model
from elasticbem.meshes import Mesh
from elasticbem.model import BoundaryActions
from elasticbem.material import kernels,gradients
from elasticbem.precision import fields,QuadraturePolicy


def model_for(angular,axis_h=None,pressure=5.):
    if not np.isfinite(pressure) or pressure<=0:raise ValueError('Positive finite pressure required.')
    model=cylinder_model(angular,2,pressure=pressure,plastic=False,boundary_h=10.)
    spec=model['regions'][0];vertices=np.array(spec['vertices'])
    for a,m,b in spec['elements']:
        r=np.linalg.norm(vertices[a])
        if abs(r-np.linalg.norm(vertices[b]))<1e-12:vertices[m]*=r/np.linalg.norm(vertices[m])
    spec['vertices']=vertices.tolist();mesh=Mesh(vertices,spec['elements'],2,2)
    if axis_h is not None:
        if not np.isfinite(axis_h) or axis_h<=0:raise ValueError('Positive finite symmetry-edge size required.')
        new_vertices=[];elements=[];conditions=[]
        for e,bc in enumerate(spec['boundary_conditions']):
            element=bc['elements'][0]
            n=max(1,int(np.ceil(3*mesh.element_length[element]/axis_h))) if 'symmetry' in group(mesh,element) else 1
            t=np.linspace(0,1,n+1);t=t**3/(t**3+(1-t)**3);cuts=2*t-1
            for lo,hi in zip(cuts,cuts[1:]):
                y=mesh.geometry(element,np.array([[lo],[(lo+hi)/2],[hi]]))[0]
                start=len(new_vertices);new_vertices.extend(y.tolist());elements.append([start,start+1,start+2])
                conditions.append(dict(elements=[len(elements)-1],type=bc['type'],values=bc['values']))
        # Merge loop endpoints while keeping each quadratic midpoint independent.
        unique={};mapped=[];nodes=[]
        for v in new_vertices:
            key=tuple(np.round(v,14))
            if key not in unique:unique[key]=len(nodes);nodes.append(v)
            mapped.append(unique[key])
        spec.update(vertices=nodes,elements=[[mapped[i] for i in e] for e in elements],boundary_conditions=conditions)
        mesh=Mesh(nodes,spec['elements'],2,2)
    for bc in spec['boundary_conditions']:
        e=bc['elements'][0]
        if group(mesh,e)=='inner':bc['values']=(-pressure*mesh.normal[e*3:(e+1)*3]).tolist()
    model['solver']=dict(backend='dense');return model


def correction(mesh,mat,point,nodal,interior=False,epsabs=2e-14,pressure=5.):
    result=np.zeros(6 if interior else 2);error=0.
    for e in range(mesh.ne):
        if group(mesh,e)!='inner':continue
        samples=nodal[e*3:(e+1)*3]
        st,distance=mesh.closest(e,point)
        def integrand(value):
            param=np.array([[value]]);y,j,n=mesh.geometry(e,param)
            delta=-pressure*n[0]-mesh.shape(param)[0]@samples
            U,_=kernels(point[None],y,mat,traction=False)
            u=(U[0,0]@delta)*j[0]
            if not interior:return u
            dU,_=gradients(point,y,n,mat,traction=False)
            grad=np.einsum('ijk,j->ik',dU[0],delta)*j[0]
            return np.r_[u,grad.ravel()]
        # Splitting avoids sampling a coincident logarithmic kernel.
        cut=float(st[0]);breaks=[-1.,cut,1.] if -1.<cut<1. else [-1.,1.]
        for a,b in zip(breaks,breaks[1:]):
            value,estimate=quad_vec(integrand,a,b,epsabs=epsabs,epsrel=1e-11,limit=400)
            result+=value;error+=estimate
    if not np.isfinite(result).all() or not np.isfinite(error) or error>max(10*epsabs,1e-10*np.linalg.norm(result)):
        raise ValueError('Pointwise pressure correction quadrature unresolved.')
    return result,float(error)


def run(angular,axis_h=None,pressure=5.):
    start=time.perf_counter();model=model_for(angular,axis_h,pressure)
    suffix='' if axis_h is None else f'_axis{axis_h:g}'
    if pressure!=5.:suffix+=f'_p{pressure:g}'
    out=OUT/f'C2/quadratic_exact_pressure_a{angular}{suffix}'
    out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model)
    actions=BoundaryActions.from_model(model);region=actions.regions[0];mesh=region['mesh'];mat=region['mat']
    corrections=[];estimates=[]
    for point in mesh.x:
        value,error=correction(mesh,mat,point,actions.t0[0],pressure=pressure);corrections.append(value);estimates.append(error)
    delta=np.array(corrections).ravel();rhs=-actions.apply(actions.u0,actions.t0)+delta
    A=actions.operator();z,info=gmres(A,rhs,M=LinearOperator((actions.n,actions.n),matvec=actions.pre,dtype=float),rtol=1e-12,atol=0,restart=100,maxiter=500)
    residual=float(np.linalg.norm(A@z-rhs)/np.linalg.norm(rhs))
    if info!=0 or residual>2e-12:raise ValueError('Curved pressure boundary solve unmet.')
    uu,tt=actions.decode(z);u=uu[0]+actions.u0[0];t=tt[0]+actions.t0[0]
    write(out/'boundary_fields.json',dict(points=mesh.x.tolist(),u=u.tolist(),t=t.tolist(),known_pressure_correction=delta.tolist()))
    by=integrate_boundary(mesh,t,64)
    s,w=mesh.regular_rule(96);force=np.zeros(2);scale=0.;moment=0.
    for e in range(mesh.ne):
        y,j,n=mesh.geometry(e,s);tr=-pressure*n if group(mesh,e)=='inner' else mesh.shape(s)@t[e*3:(e+1)*3]
        force+=(w*j)@tr;scale+=float((w*j)@np.linalg.norm(tr,axis=1));moment+=float((w*j)@(y[:,0]*tr[:,1]-y[:,1]*tr[:,0]))
    radius,theta=np.meshgrid([1.07,1.22,1.43,1.68,1.82],[.17,.38,.77,1.11,1.39],indexing='ij')
    r=radius.ravel();angle=theta.ravel();er=np.c_[np.cos(angle),np.sin(angle)];points=r[:,None]*er
    ri,ti=np.meshgrid([1.0001,1.001,1.01,1.99,1.995],[.013,.077,.219,.691,1.021,1.51,1.5578],indexing='ij')
    independent=np.c_[ri.ravel()*np.cos(ti.ravel()),ri.ravel()*np.sin(ti.ravel())]
    points=np.vstack([points,independent]);r=np.linalg.norm(points,axis=1);er=points/r[:,None];et=np.c_[-er[:,1],er[:,0]]
    uv,stress,checks=fields(points,mesh,mat,u,t,QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000))
    field_errors=[]
    for i,point in enumerate(points):
        value,error=correction(mesh,mat,point,actions.t0[0],True,pressure=pressure)
        uv[i]+=value[:2];grad=value[2:].reshape(2,2);stress[i]+=mat.stress((grad+grad.T)/2);field_errors.append(error)
    ref=np.zeros_like(stress);a=pressure/3;b=4*pressure/3
    ref[:,:2,:2]=(a-b/r**2)[:,None,None]*er[:,:,None]*er[:,None,:]+(a+b/r**2)[:,None,None]*et[:,:,None]*et[:,None,:];ref[:,2,2]=2*.3*a
    refu=((1+.3)/30000*((1-2*.3)*a*r+b/r))[:,None]*er
    write(out/'field_samples.json',dict(points=points.tolist(),u=uv.tolist(),stress=stress.tolist(),expected_stress=ref.tolist(),expected_u=refu.tolist(),quadrature=checks,pressure_correction_error=field_errors))
    write(out/'force_by_boundary.json',dict(nodal_pressure_integrals=by,pointwise_pressure_total_force=force.tolist(),pointwise_pressure_denominator=scale,pointwise_pressure_moment=moment))
    write(out/'report.json',dict(status='ELASTIC_CURVED_CONTROL',boundary_residual=residual,force_relative=float(np.linalg.norm(force)/scale),
        pressure=pressure,fixed25=25,stress_relative=float(np.linalg.norm(stress[:25]-ref[:25])/np.linalg.norm(ref[:25])),displacement_relative=float(np.linalg.norm(uv[:25]-refu[:25])/np.linalg.norm(refu[:25])),
        maximum_independent_stress=float(max(np.linalg.norm(stress[25:]-ref[25:],axis=(1,2))/np.maximum(1e-12,np.linalg.norm(ref[25:],axis=(1,2))))),
        all_field_quadratures_converged=all(c['converged'] for c in checks),maximum_boundary_pressure_correction_error=max(estimates),seconds=time.perf_counter()-start,
        scope='Quadratic geometry with pointwise normal pressure, Dense elastic control. Curved plastic supports and FMM remain pending.'))
    print(angular,np.linalg.norm(force)/scale,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--angular',type=int,default=40);parser.add_argument('--axis-h',type=float);parser.add_argument('--pressure',type=float,default=5.);args=parser.parse_args()
    with threadpool_limits(1):run(args.angular,args.axis_h,args.pressure)
