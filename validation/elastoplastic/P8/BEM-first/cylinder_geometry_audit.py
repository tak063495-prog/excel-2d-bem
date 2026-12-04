"""Independent geometry/pressure audit and pure elastic cylinder controls."""
import argparse
import copy
import time
import numpy as np
from threadpoolctl import threadpool_limits
from relocate_case3 import HERE,read,write,digest
from elasticbem.benchmarks import cylinder_model
from elasticbem.meshes import Mesh
from elasticbem.model import solve_model
from elasticbem.precision import fields,QuadraturePolicy

OUT=HERE/'cylinder_geometry'


def group(mesh,e):
    a,b=mesh.curves[e,[0,-1]]
    if max(abs(a[1]),abs(b[1]))<1e-10:return 'horizontal_symmetry'
    if max(abs(a[0]),abs(b[0]))<1e-10:return 'vertical_symmetry'
    return 'inner' if np.linalg.norm((a+b)/2)<1.5 else 'outer'


def integrate_boundary(mesh,traction,order):
    s,w=mesh.regular_rule(order);result={}
    for e in range(mesh.ne):
        name=group(mesh,e);row=result.setdefault(name,dict(force=np.zeros(2),moment=0.,scale=0.,length=0.))
        y,j,n=mesh.geometry(e,s)
        t=mesh.shape(s)@traction[mesh.nfield*e:mesh.nfield*(e+1)]
        row['force']+=(w*j)@t;row['moment']+=float((w*j)@(y[:,0]*t[:,1]-y[:,1]*t[:,0]))
        row['scale']+=float((w*j)@np.linalg.norm(t,axis=1));row['length']+=float(w@j)
    return {k:dict(v,force=v['force'].tolist()) for k,v in result.items()}


def geometry():
    (OUT/'C1').mkdir(parents=True,exist_ok=True)
    rows=[]
    for angular in (16,24,32,40,64):
        model=cylinder_model(angular,2,plastic=False,boundary_h=10.)
        spec=model['regions'][0]
        for kind in ('chord','quadratic'):
            vertices=np.array(spec['vertices']).copy()
            if kind=='quadratic':
                for a,m,b in spec['elements']:
                    r=np.linalg.norm(vertices[a])
                    if abs(r-np.linalg.norm(vertices[b]))<1e-12:vertices[m]*=r/np.linalg.norm(vertices[m])
            mesh=Mesh(vertices,spec['elements'],2,2);s,w=mesh.regular_rule(64)
            area=0.;length={'inner':0.,'outer':0.};force=np.zeros(2);moment=0.;sag=0.;nodal=np.zeros_like(mesh.x)
            for e in range(mesh.ne):
                y,j,n=mesh.geometry(e,s);name=group(mesh,e)
                area+=.5*float((w*j)@np.sum(y*n,axis=1))
                if name in length:
                    length[name]+=float(w@j);r=1. if name=='inner' else 2.
                    sag=max(sag,float(max(abs(np.linalg.norm(y,axis=1)-r))))
                if name=='inner':
                    t=-5.*n;force+=(w*j)@t;moment+=float((w*j)@(y[:,0]*t[:,1]-y[:,1]*t[:,0]))
                    nodal[3*e:3*(e+1)]=-5.*mesh.geometry(e,mesh.param_nodes)[2]
            np.testing.assert_allclose(force,[5.,5.],atol=1e-12,rtol=0.)
            sampled=integrate_boundary(mesh,nodal,64)['inner']
            rows.append(dict(angular=angular,kind=kind,area=area,area_error=abs(area-3*np.pi/4)/(3*np.pi/4),
                arc_lengths=length,maximum_radial_geometry_error_m=sag,exact_normal_pressure_force=force.tolist(),
                exact_normal_pressure_moment=moment,nodal_pressure_force=sampled['force'],
                nodal_pressure_force_error=float(np.linalg.norm(np.array(sampled['force'])-[5.,5.])),
                all_planar=bool(all(mesh.planar)),minimum_Jacobian=float(min(mesh.geometry(e,s)[1].min() for e in range(mesh.ne)))))
    write(OUT/'C1/geometry_metrics.json',dict(status='PASS_GEOMETRY_AND_EXACT_PRESSURE_AUDIT',rows=rows,
        exact_circle=dict(area=3*np.pi/4,inner_length=np.pi/2,outer_length=np.pi,normal_pressure_force=[5.,5.],pressure_moment=0.),
        scope='Analytic exact-circle reference and production chord/quadratic geometry quadrature. Curved BEM pressure RHS and curved plastic supports are separate pending work.'))


def elastic(folder,label,accurate=False):
    start=time.perf_counter();original=read(folder/'input.json');model=copy.deepcopy(original)
    spec=model['regions'][0];spec['material']['model']='elastic';spec.pop('plastic_support')
    for bc in spec['boundary_conditions']:bc['values']=(.5*np.array(bc['values'])).tolist()
    model['linear_solver']=dict(rtol=1e-12,maxiter=500,restart=100)
    if accurate:model['integration']=dict(model.get('integration',{}),boundary_order=96,boundary_de_level=4,self_order=48)
    out=OUT/'C0'/label;out.mkdir(parents=True,exist_ok=False);write(out/'input.json',model)
    regions,uu,tt,report=solve_model(model)
    if not report['converged']:raise ValueError(report)
    mesh=regions[0]['mesh'];mat=regions[0]['mat']
    by_order={str(order):integrate_boundary(mesh,tt[0],order) for order in (32,64)}
    total=sum((np.array(v['force']) for v in by_order['64'].values()),np.zeros(2))
    denominator=sum(v['scale'] for v in by_order['64'].values())
    difference=max(np.linalg.norm(np.array(by_order['32'][k]['force'])-v['force']) for k,v in by_order['64'].items())
    force=dict(by_quadrature_order=by_order,total_force=total.tolist(),denominator=denominator,
               relative_force_imbalance=float(np.linalg.norm(total)/denominator),maximum_32_64_force_difference=float(difference))
    write(out/'force_by_boundary.json',force)
    np.testing.assert_allclose(by_order['64']['inner']['force'],[5.,5.],atol=1e-11)
    radii,angles=np.meshgrid([1.07,1.22,1.43,1.68,1.82],[.17,.38,.77,1.11,1.39],indexing='ij')
    fixed=np.c_[radii.ravel()*np.cos(angles.ravel()),radii.ravel()*np.sin(angles.ravel())]
    radii,angles=np.meshgrid([1.0001,1.001,1.01,1.99,1.995],[.013,.077,.219,.691,1.021,1.51,1.5578],indexing='ij')
    independent=np.c_[radii.ravel()*np.cos(angles.ravel()),radii.ravel()*np.sin(angles.ravel())]
    points=np.vstack([fixed,independent]);r=np.linalg.norm(points,axis=1);er=points/r[:,None];et=np.c_[-er[:,1],er[:,0]]
    u,stress,checks=fields(points,mesh,mat,uu[0],tt[0],QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True))
    A=5./3;B=20./3
    sr=A-B/r**2;st=A+B/r**2;expected=np.zeros_like(stress)
    expected[:,:2,:2]=sr[:,None,None]*er[:,:,None]*er[:,None,:]+st[:,None,None]*et[:,:,None]*et[:,None,:];expected[:,2,2]=2*.3*A
    expected_u=((1+.3)/30000*((1-2*.3)*A*r+B/r))[:,None]*er
    errors=np.linalg.norm(stress-expected,axis=(1,2))/np.maximum(1.,np.linalg.norm(expected,axis=(1,2)))
    du=np.linalg.norm(u-expected_u,axis=1)/np.linalg.norm(expected_u,axis=1)
    write(out/'field_samples.json',dict(points=points.tolist(),fixed25=25,displacement=u.tolist(),stress=stress.tolist(),
        expected_stress=expected.tolist(),expected_displacement=expected_u.tolist(),relative_stress=errors.tolist(),relative_displacement=du.tolist(),quadrature=checks))
    write(out/'boundary_fields.json',dict(points=mesh.x.tolist(),u=uu[0].tolist(),t=tt[0].tolist()))
    write(out/'report.json',dict(status='ELASTIC_CONTROL',linear=report,force=force['relative_force_imbalance'],
        fixed25_stress_relative_norm=float(np.linalg.norm(stress[:25]-expected[:25])/np.linalg.norm(expected[:25])),
        fixed25_displacement_relative_norm=float(np.linalg.norm(u[:25]-expected_u[:25])/np.linalg.norm(expected_u[:25])),
        maximum_independent_stress=float(max(errors[25:])),maximum_independent_displacement=float(max(du[25:])),
        all_field_quadratures_converged=all(c['converged'] for c in checks),seconds=time.perf_counter()-start,
        source_input_hash=digest(folder/'input.json'),pressure=5.,scope='Frozen chord geometry, elastic model, no plastic support generation.'))
    print(label,force['relative_force_imbalance'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--elastic',choices=['old40','fine40']);parser.add_argument('--accurate',action='store_true');args=parser.parse_args()
    with threadpool_limits(1):
        geometry()
        if args.elastic:elastic(HERE/'refinement'/('cylinder40-band' if args.elastic=='old40' else 'cylinder40-band-h0016'),args.elastic+('-accurate' if args.accurate else ''),args.accurate)
