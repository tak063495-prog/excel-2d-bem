"""Independent point chunks; identical original field evaluator in each process."""
import concurrent.futures
import os
import numpy as np
from relocate_case3 import HERE,ROOT,read,write,digest
from curved_cpu_jobs import counts
from curved_field_geometry_cache import GeometryCache
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.precision import fields,QuadraturePolicy


def initialize(spec,u,t,expected):
    global WORK
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    assert all(digest(HERE/name)==value for name,value in expected.items())
    mesh=GeometryCache.wrap(Mesh(spec['vertices'],spec['elements'],2,2));m=spec['material']
    WORK=(mesh,Material(m['E'],m['nu'],2,'plane_strain'),u,t)


def chunk(points,keep_reports):
    mesh,mat,u,t=WORK
    policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True)
    uv,stress,reports=fields(points,mesh,mat,u,t,policy)
    if not all(r['converged'] for r in reports):raise RuntimeError('Boundary chunk quadrature unmet: '+str([r for r in reports if not r['converged']]))
    return uv,stress,reports if keep_reports else None,os.getpid()


def evaluate(points,spec,u,t,*,workers=8,chunk_size=256,dynamic=True,keep_reports=False,progress=None):
    if type(workers) is not int or not 1<=workers<=8 or type(chunk_size) is not int or chunk_size<1:raise ValueError('Bounded positive worker and chunk counts required.')
    points=np.asarray(points,float);uv=np.empty((len(points),2));stress=np.empty((len(points),3,3));reports=[None]*len(points) if keep_reports else None
    expected={name:digest(HERE/name) for name in ('curved_parallel_boundary.py','curved_cpu_jobs.py','curved_field_geometry_cache.py')}
    starts=list(range(0,len(points),chunk_size));active={};pids=set();done=0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(spec,u,t,expected)) as pool:
        while starts or active:
            total,owned=counts() if dynamic else (0,0)
            capacity=max(1,min(workers,workers-(total-owned))) if dynamic else workers
            while starts and len(active)<capacity:
                start=starts.pop(0);stop=min(start+chunk_size,len(points))
                active[pool.submit(chunk,points[start:stop],keep_reports)]=(start,stop)
            completed,_=concurrent.futures.wait(active,timeout=5,return_when=concurrent.futures.FIRST_COMPLETED)
            for future in completed:
                start,stop=active.pop(future);a,b,r,pid=future.result();uv[start:stop]=a;stress[start:stop]=b
                if keep_reports:reports[start:stop]=r
                pids.add(pid);done+=stop-start
                if progress:progress(done,len(points))
    return uv,stress,dict(worker_pids=sorted(pids),point_count=len(points),chunk_size=chunk_size,maximum_workers=workers,dynamic_cpu_budget=dynamic),reports


def verify():
    from cylinder_geometry_audit import OUT
    from plot_cases import decode
    rows=[]
    for name in ('nonlinear_a16_r24_band20_fixed_boundary_arc4','nonlinear_a16_r24_band20_fixed_boundary_arc16'):
        folder=OUT/'C3'/name;spec=read(folder/'input.json')['regions'][0];mesh=GeometryCache.wrap(Mesh(spec['vertices'],spec['elements'],2,2));m=spec['material']
        mat=Material(m['E'],m['nu'],2,'plane_strain');u,t=decode(mesh,spec,dict(coupled=read(folder/'frames.json')['frames'][-1]))
        r=np.array([1.0001,1.08,1.3,1.6,1.9,1.9999]);angle=np.array([.17,.38,.77,1.11,1.39,.691]);points=np.c_[r*np.cos(angle),r*np.sin(angle)]
        policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True)
        a=fields(points,mesh,mat,u,t,policy);b=evaluate(points,spec,u,t,workers=2,chunk_size=1,dynamic=False,keep_reports=True)
        np.testing.assert_array_equal(a[0],b[0]);np.testing.assert_array_equal(a[1],b[1]);assert len(b[2]['worker_pids'])==2
        for left,right in zip(a[2],b[3]):
            assert left['converged'] and right['converged']
            assert {k:v for k,v in left.items() if k!='seconds'}=={k:v for k,v in right.items() if k!='seconds'}
        rows.append(dict(name=name,points=len(points),two_processes_verified=True,fields_and_quadrature_reports_bitwise_equal=True))
    write(OUT/'C3/boundary_parallel_regression.json',dict(status='PASS',rows=rows,
        helper_hashes={name:digest(HERE/name) for name in ('curved_parallel_boundary.py','curved_cpu_jobs.py','curved_field_geometry_cache.py')},
        precision_hash=digest(ROOT/'source/elastic_bem_unified/elasticbem/precision.py'),mesh_hash=digest(ROOT/'source/elastic_bem_unified/elasticbem/meshes.py'),
        scope='Identical independent point evaluations; no summation order, kernel, quadrature, tolerance or saved state changed.'))
    print(rows,flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
