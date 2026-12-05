"""Frozen positive area-weighted cylinder samples for acceptance policy v3."""
import argparse
import copy
import hashlib
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from threadpoolctl import threadpool_limits
from relocate_case3 import HERE,read,write,digest,solver_provenance
from compare_refinements import checked_state,recount_cylinder
from plot_cases import decode
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.adaptive_support import AdaptiveSolver
from elasticbem.precision import QuadraturePolicy
from elasticbem.benchmarks import cylinder_reference
from elasticbem.adaptive_geometry import boundary_polygon

OUT=HERE.parent.parent/'acceptance_v3/cylinder'


def sample_set(order):
    z,w=leggauss(order);r=1+(z+1)/2;theta=(z+1)*np.pi/4
    rr,tt=np.meshgrid(r,theta,indexing='ij');weights=(w[:,None]/2*w[None,:]*np.pi/4*rr).ravel()
    points=np.c_[rr.ravel()*np.cos(tt.ravel()),rr.ravel()*np.sin(tt.ravel())]
    return dict(order=order,points=points.tolist(),weights=weights.tolist(),area=float(sum(weights)),
        domain='Quarter annulus 1<r<2. Positive polar Gauss weights. All evaluation points must lie in the common polygon interior.',
        stress_floor_kPa=1.,displacement_floor_m=1e-12)


def run(name,order):
    folder=HERE/'refinement'/name;out=OUT/name/f'gauss{order}'
    if out.exists() and any(out.iterdir()):raise FileExistsError('Completed or partial audit output already exists.')
    out.mkdir(parents=True,exist_ok=True)
    grid=read(OUT/f'samples{order}.json');x=np.array(grid['points']);weight=np.array(grid['weights'])
    if grid!=sample_set(order) or not np.all(weight>0.) or not np.isclose(sum(weight),3*np.pi/4,rtol=1e-13):
        raise ValueError('Frozen sample coordinates or positive area weights differ from the declared rule.')
    provenance=solver_provenance(__file__)
    provenance['audit_helper_LF_sha256']={name:digest(HERE/name) for name in ('compare_refinements.py','plot_cases.py','relocate_case3.py')}
    write(out/'provenance.json',provenance)
    model=read(folder/'input.json');spec=model['regions'][0];m=spec['material'];raw=read(folder/'accepted.json');state=checked_state(raw)
    identity=copy.deepcopy(model);identity.pop('nonlinear',None);identity.pop('load_steps',None)
    assert state.signature==hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert state.factors==(.5,.75,.9,1.)
    certified=recount_cylinder(folder)
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);mat=Material(m['E'],m['nu'],2,'plane_strain');par=MCParameters(m['E'],m['nu'],m['c'],0.,0.)
    polygon=np.array(boundary_polygon(mesh));a=polygon[None]-x[:,None];b=np.roll(a,-1,axis=1)
    winding=np.sum(np.arctan2(a[:,:,0]*b[:,:,1]-a[:,:,1]*b[:,:,0],np.sum(a*b,axis=2)),axis=1)
    assert np.all(abs(winding)>np.pi),'Frozen points outside a candidate geometry; no projection or omission allowed.'
    cells=[SupportCell(s['vertices']) for s in spec['plastic_support']];sources=[]
    for cell,s in zip(cells,state.plastic_states):
        P=par.elastic.stress(s.plastic_strain)
        if np.any(P):sources.append((cell,PolynomialStress(cell.center,{(0,0):P})))
    mesh.plastic_sources=sources;u,t=decode(mesh,spec,dict(coupled=raw))
    evaluator=object.__new__(AdaptiveSolver);evaluator.policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True)
    uv,sv,field_reports=evaluator._constant_fields2d(x,dict(mesh=mesh,mat=mat),u,t)
    if not all(report['converged'] for report in field_reports):raise RuntimeError('Independent area samples did not meet field quadrature tolerance.')
    errors=[report['error_estimate'] for report in field_reports]
    r=np.linalg.norm(x,axis=1);er=x/r[:,None];et=np.c_[-er[:,1],er[:,0]]
    ref=cylinder_reference(r,10.,cohesion=m['c'],E=m['E'],nu=m['nu'])
    expected=np.zeros_like(sv);expected[:,:2,:2]=ref['radial_stress'][:,None,None]*er[:,:,None]*er[:,None,:]+ref['hoop_stress'][:,None,None]*et[:,:,None]*et[:,None,:];expected[:,2,2]=ref['axial_stress']
    eu=ref['radial_displacement'][:,None]*er
    ds=np.linalg.norm(sv-expected,axis=(1,2));du=np.linalg.norm(uv-eu,axis=1)
    abs_s=float(np.sqrt(weight@(ds*ds)));abs_u=float(np.sqrt(weight@(du*du)))
    den_s=max(float(np.sqrt(weight@np.sum(expected**2,axis=(1,2)))),grid['stress_floor_kPa']*np.sqrt(sum(weight)))
    den_u=max(float(np.sqrt(weight@np.sum(eu**2,axis=1))),grid['displacement_floor_m']*np.sqrt(sum(weight)))
    relative=ds/np.maximum(grid['stress_floor_kPa'],np.linalg.norm(expected,axis=(1,2)))
    worst=int(np.argmax(relative));bands=[]
    for a,b in ((1.,1.25),(1.25,1.5),(1.5,2.)):
        mask=(r>=a)&(r<b);bands.append(dict(radial_interval=[a,b],maximum_relative_stress=float(max(relative[mask])),weighted_absolute_RMS_kPa=float(np.sqrt(np.average(ds[mask]**2,weights=weight[mask])))))
    write(out/'fields.json',dict(points=x.tolist(),weights=weight.tolist(),u=uv.tolist(),stress=sv.tolist(),expected_u=eu.tolist(),expected_stress=expected.tolist(),error_estimates=errors))
    write(out/'report.json',dict(schema_version=3,status='AREA_WEIGHTED_SAMPLES_COMPLETE',stress_L2=abs_s/den_s,displacement_L2=abs_u/den_u,
        stress_absolute_L2_kPa_m=abs_s,displacement_absolute_L2_m2=abs_u,maximum_relative_stress=float(max(relative)),worst_point=x[worst].tolist(),radial_bands=bands,
        certified_history=certified,input_hash=digest(folder/'input.json'),history_hash=digest(folder/'accepted.json'),sample_hash=digest(OUT/f'samples{order}.json'),
        scope='Area-weighted discrete L2 at common interior samples. Independent quadrature orders and factor-wise convergence are assessed separately.'))
    print(name,order,abs_s/den_s,abs_u/den_u,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--name',required=True);parser.add_argument('--order',type=int,choices=[12,24,36],default=24);args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    for n in (12,24,36):
        path=OUT/f'samples{n}.json'
        if not path.exists():write(path,sample_set(n))
    if not (OUT/'provenance.json').exists():write(OUT/'provenance.json',solver_provenance(__file__))
    with threadpool_limits(1):run(args.name,args.order)
