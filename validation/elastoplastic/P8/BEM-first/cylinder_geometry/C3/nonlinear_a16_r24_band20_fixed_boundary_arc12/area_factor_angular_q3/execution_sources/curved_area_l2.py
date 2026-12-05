"""Area audit of saved curved P0 states; fresh maps plus scalar source oracle."""
import argparse
import copy
import hashlib
import json
import numpy as np
from scipy.optimize import brentq
from relocate_case3 import HERE,ROOT,read,write,digest,solver_provenance
from compare_refinements import checked_state,physical
from cylinder_geometry_audit import OUT
from curved_pressure_control import correction
from curved_pressure_batch import evaluate as pressure_evaluate
from curved_actual_sources import evaluate as actual_source,contains
from mapped_curved_sources import load_sector
from curved_field_geometry_cache import GeometryCache
from curved_parallel_boundary import evaluate as parallel_boundary_evaluate
from plot_cases import decode
from elasticbem.meshes import Mesh,geom_line
from elasticbem.material import Material
from elasticbem.constitutive_mc import MCParameters
from elasticbem.plastic_support import PolynomialStress
from elasticbem.plastic_integrals import source_fields
from elasticbem.precision import fields,QuadraturePolicy
from elasticbem.benchmarks import cylinder_reference


def local_coordinates(points,cell):
    if hasattr(cell,'radial_coordinates'):return cell.radial_coordinates(points)
    theta=np.arctan2(points[:,1],points[:,0]);r=np.linalg.norm(points,axis=1)
    result=np.full(len(points),np.nan)
    for i in np.flatnonzero((theta>cell.lo)&(theta<cell.hi)):
        target=points[i]/r[i]
        def cross(s):
            g=geom_line(np.array([[s]]),2)[0][0]@cell.direction_controls
            return g[0]*target[1]-g[1]*target[0]
        s=brentq(cross,-1.,1.,xtol=1e-14)
        g=geom_line(np.array([[s]]),2)[0][0]@cell.direction_controls
        result[i]=r[i]/np.linalg.norm(g)
    return result


def main(folder,order,sample_file=None,label=None,pressure_batch=False,geometry_cache=True,parallel_boundary=True):
    parallel_boundary=parallel_boundary and geometry_cache
    if geometry_cache:
        regression=read(OUT/'C3/field_geometry_cache_regression.json')
        assert regression['status']=='PASS' and regression['source_hash']==digest(HERE/'curved_field_geometry_cache.py')
        assert regression['precision_source_hash']==digest(ROOT/'source/elastic_bem_unified/elasticbem/precision.py')
        assert regression['mesh_source_hash']==digest(ROOT/'source/elastic_bem_unified/elasticbem/meshes.py')
    if parallel_boundary:
        proof=read(OUT/'C3/boundary_parallel_regression.json');assert proof['status']=='PASS'
        assert all(digest(HERE/name)==value for name,value in proof['helper_hashes'].items())
        assert proof['precision_hash']==digest(ROOT/'source/elastic_bem_unified/elasticbem/precision.py') and proof['mesh_hash']==digest(ROOT/'source/elastic_bem_unified/elasticbem/meshes.py')
    if label is not None and (not label.isidentifier()):raise ValueError('A plain identifier is required for an audit label.')
    audit=folder/(label or f'area_gauss{order}');audit.mkdir(parents=True,exist_ok=False)
    helper_names=('curved_area_l2.py','curved_actual_sources.py','curved_pressure_control.py','curved_pressure_batch.py','verify_curved_sources.py','mapped_curved_sources.py','curved_field_geometry_cache.py','curved_parallel_boundary.py','curved_cpu_jobs.py')
    archive=audit/'execution_sources';archive.mkdir()
    for name in helper_names:(archive/name).write_bytes((HERE/name).read_bytes())
    provenance=solver_provenance(__file__)
    provenance['helper_LF_sha256']={name:digest(archive/name) for name in helper_names}
    provenance['capture_timing']='Before field evaluation; exact helper copies retained.'
    write(audit/'provenance.json',provenance)
    sample_path=sample_file or HERE.parent.parent/f'acceptance_v3/cylinder/samples{order}.json';sample=read(sample_path)
    points=np.array(sample['points']);w=np.array(sample['weights'])
    assert np.isfinite(points).all() and np.isfinite(w).all() and np.all(w>0.)
    assert np.isclose(sum(w),3*np.pi/4,rtol=1e-13)
    model=read(folder/'input.json');spec=model['regions'][0];m=spec['material'];raw=read(folder/'frames.json')['frames']
    states=[checked_state(f) for f in raw];state=states[-1];report=read(folder/'report.json')
    assert report['status']=='ACCEPTED_PATH' and state.factors==(.5,.75,.9,1.)
    identity=copy.deepcopy(model);identity.pop('load_steps',None);identity.pop('nonlinear',None)
    assert state.signature==hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert model['state']=='plane_strain' and m['phi_deg']==m['psi_deg']==0
    assert all(s.signature==state.signature and len(s.factors)==i for i,s in enumerate(states))
    assert all(b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
    checks=physical(read(folder/'physical.json')+[report['large_increment']['physical']])
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);mat=Material(m['E'],m['nu'],2,'plane_strain')
    if geometry_cache:mesh=GeometryCache.wrap(mesh)
    par=MCParameters(m['E'],m['nu'],m['c'],0.,0.);cells=[load_sector(s) for s in spec['plastic_support']]
    cache={};masks=[];coverage=np.zeros(len(points),int)
    for cell in cells:
        pieces=getattr(cell,'direction_segments',[(cell.lo,cell.hi,getattr(cell,'direction_controls',None))])
        key=tuple((lo,hi,np.asarray(g).tobytes()) for lo,hi,g in pieces)
        if key not in cache:cache[key]=local_coordinates(points,cell)
        rho=cache[key];finite=np.isfinite(rho)
        assert not np.any(finite&((abs(rho-cell.a)<1e-12)|(abs(rho-cell.b)<1e-12))),'Frozen point exactly on source interface.'
        mask=finite&(rho>cell.a)&(rho<cell.b);masks.append(mask);coverage+=mask
    assert np.all(coverage==1),'Frozen samples outside curved coverage or within overlapping supports.'
    u,t=decode(mesh,spec,dict(coupled=raw[-1]))
    if parallel_boundary:
        def progress(done,total):print(folder.name,'boundary_fields',done,total,flush=True)
        uv,stress,execution,_=parallel_boundary_evaluate(points,spec,u,t,progress=progress)
        write(audit/'boundary_execution.json',execution)
    else:
        boundary_u=[];boundary_stress=[]
        for start in range(0,len(points),256):
            bu,bs,quad=fields(points[start:start+256],mesh,mat,u,t,QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True))
            assert all(q['converged'] for q in quad)
            boundary_u.append(bu);boundary_stress.append(bs)
            if start==0 or (start//256+1)%4==0:
                print(folder.name,'boundary_fields',min(start+256,len(points)),len(points),flush=True)
        uv=np.concatenate(boundary_u);stress=np.concatenate(boundary_stress)
    nodal=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        for e in bc['elements']:
            nodal[3*e:3*(e+1)]=np.where(np.array(bc['type'])=='t',np.asarray(bc['values']),0.)
    if pressure_batch:
        values=np.concatenate([pressure_evaluate(points[start:start+256],mesh,mat,nodal,True,model['normal_pressure'])[0] for start in range(0,len(points),256)])
    else:values=[correction(mesh,mat,x,nodal,True,pressure=model['normal_pressure'])[0] for x in points]
    for i,value in enumerate(values):
        uv[i]+=value[:2];grad=value[2:].reshape(2,2);stress[i]+=mat.stress((grad+grad.T)/2)
    oracle_ids=np.linspace(0,len(points)-1,5,dtype=int);source_u=np.zeros_like(uv);source_s=np.zeros_like(stress)
    oracle_u=np.zeros((5,2));oracle_s=np.zeros((5,3,3));maps=[]
    for i,(cell,s,mask) in enumerate(zip(cells,state.plastic_states,masks)):
        P=par.elastic.stress(s.plastic_strain)
        if not np.any(P):continue
        assert np.array_equal(mask,contains(points,cell))
        poly=PolynomialStress(cell.center,{(0,0):P})
        su,ss,qr=actual_source(points,cell,poly,mat,True)
        source_u+=su;source_s+=ss
        ref=source_fields(points[oracle_ids],cell,PolynomialStress(cell.center,{(0,0):P}),mat)
        oracle_u+=ref.displacement;oracle_s+=ref.stress;maps.append(dict(source=i,quadrature=qr))
        if (i+1)%64==0:print(folder.name,'actual_sources',i+1,len(cells),flush=True)
    np.testing.assert_allclose(source_u[oracle_ids],oracle_u,atol=1e-10,rtol=1e-6)
    np.testing.assert_allclose(source_s[oracle_ids],oracle_s,atol=1e-6,rtol=1e-6)
    uv+=source_u;stress+=source_s
    r=np.linalg.norm(points,axis=1);er=points/r[:,None];et=np.c_[-er[:,1],er[:,0]]
    ref=cylinder_reference(r,model['normal_pressure'],cohesion=m['c'],E=m['E'],nu=m['nu'])
    exact=np.zeros_like(stress);exact[:,:2,:2]=ref['radial_stress'][:,None,None]*er[:,:,None]*er[:,None,:]+ref['hoop_stress'][:,None,None]*et[:,:,None]*et[:,None,:];exact[:,2,2]=ref['axial_stress']
    eu=ref['radial_displacement'][:,None]*er
    ds=np.linalg.norm(stress-exact,axis=(1,2));du=np.linalg.norm(uv-eu,axis=1)
    abs_s=float(np.sqrt(w@(ds*ds)));abs_u=float(np.sqrt(w@(du*du)))
    den_s=max(float(np.sqrt(w@np.sum(exact**2,axis=(1,2)))),sample['stress_floor_kPa']*np.sqrt(sum(w)))
    den_u=max(float(np.sqrt(w@np.sum(eu**2,axis=1))),sample['displacement_floor_m']*np.sqrt(sum(w)))
    write(audit/'fields.json',dict(points=points.tolist(),weights=w.tolist(),u=uv.tolist(),stress=stress.tolist(),expected_u=eu.tolist(),expected_stress=exact.tolist()))
    write(audit/'report.json',dict(status='AREA_SAMPLES_COMPLETE',stress_L2=abs_s/den_s,displacement_L2=abs_u/den_u,
        stress_absolute_L2_kPa_m=abs_s,displacement_absolute_L2_m2=abs_u,
        maximum_relative_stress=float(max(ds/np.maximum(1.,np.linalg.norm(exact,axis=(1,2))))),
        scalar_oracle_stress_absolute_difference=float(np.max(abs(source_s[oracle_ids]-oracle_s))),
        strict_physical=checks,input_hash=digest(folder/'input.json'),history_hash=digest(folder/'frames.json'),sample_hash=digest(sample_path),maps=maps,
        field_source_evaluation='Fresh actual P0 eigenstress quadrature, no assembly maps reused',pressure_batch=pressure_batch,geometry_query_cache=geometry_cache,boundary_parallel=parallel_boundary,
        scope='Saved P0 curved-cylinder area field audit, not factor-wise acceptance.'))
    print(folder.name,abs_s/den_s,abs_u/den_u,flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    from pathlib import Path
    parser=argparse.ArgumentParser();parser.add_argument('--folder',required=True);parser.add_argument('--order',type=int,choices=[12,24,36],default=24);parser.add_argument('--sample-file',type=Path);parser.add_argument('--label');parser.add_argument('--pressure-batch',action='store_true');parser.add_argument('--scalar-geometry',action='store_true');parser.add_argument('--serial-boundary',action='store_true');args=parser.parse_args()
    with threadpool_limits(1):main(OUT/args.folder,args.order,args.sample_file,args.label,args.pressure_batch,not args.scalar_geometry,not args.serial_boundary)
