"""Reuse identical geometric queries without changing quadrature or kernels."""
import numpy as np
from relocate_case3 import read,write,digest,HERE,ROOT
from elasticbem.meshes import Mesh


class GeometryCache(Mesh):
    @classmethod
    def wrap(cls,mesh):
        if mesh.dimension!=2:raise ValueError('This field-audit cache requires 2D geometry.')
        result=object.__new__(cls);result.__dict__=mesh.__dict__.copy()
        result._query_point=None;result._closest_cache={};result._polygon=None
        return result

    def recentered(self):
        if not np.any(self.vertices[0]):return self
        if not hasattr(self,'_field_local_cache'):
            self._field_local_cache=self.wrap(Mesh.recentered(self))
        return self._field_local_cache

    def closest(self,e,x):
        key=np.asarray(x,float).tobytes()
        if key!=self._query_point:self._query_point=key;self._closest_cache={}
        if e not in self._closest_cache:self._closest_cache[e]=Mesh.closest(self,e,x)
        return self._closest_cache[e]

    def inside(self,x):
        if self._polygon is None:
            self._polygon=np.concatenate([self.geometry(e,np.linspace(-1,1,65)[:-1,None])[0] for e in range(self.ne)])
        p=self._polygon-x;q=np.roll(p,-1,axis=0)
        winding=np.sum(np.arctan2(p[:,0]*q[:,1]-p[:,1]*q[:,0],np.sum(p*q,axis=1)))
        if min(self.closest(e,x)[1]/self.element_length[e] for e in range(self.ne))>.01:return abs(winding)>np.pi
        flux=0.
        for e in range(self.ne):
            _,d=self.closest(e,x);method='de' if d/self.element_length[e]<.2 else 'gauss'
            s,w=self.integration_rule(e,x,method=method,level=2,order=24);y,j,n=self.geometry(e,s);r=y-x;norm=np.linalg.norm(r,axis=1)
            flux+=w@(j*np.sum(r*n,axis=1)/norm**self.dimension)
        return abs(flux)>np.pi


def verify():
    import time
    from cylinder_geometry_audit import OUT
    from plot_cases import decode
    from elasticbem.material import Material
    from elasticbem.precision import fields,QuadraturePolicy
    rows=[]
    for name in ('nonlinear_a16_r24_band20_fixed_boundary_arc4','nonlinear_a16_r24_band20_fixed_boundary_arc16'):
        folder=OUT/'C3'/name;model=read(folder/'input.json');spec=model['regions'][0];mesh=Mesh(spec['vertices'],spec['elements'],2,2);cached=GeometryCache.wrap(mesh)
        points=np.array([[1.0001*np.cos(.17),1.0001*np.sin(.17)],[1.8*np.cos(.38),1.8*np.sin(.38)], [.8,.8], [.1,.1], [2.1,.1]])
        for point in points:
            assert mesh.inside(point)==cached.inside(point)
            for e in range(mesh.ne):
                a=mesh.closest(e,point);b=cached.closest(e,point)
                np.testing.assert_array_equal(a[0],b[0]);assert a[1]==b[1]
        m=spec['material'];mat=Material(m['E'],m['nu'],2,'plane_strain');u,t=decode(mesh,spec,dict(coupled=read(folder/'frames.json')['frames'][-1]))
        policy=QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True)
        start=time.perf_counter();a=fields(points[:3],mesh,mat,u,t,policy);plain=time.perf_counter()-start
        start=time.perf_counter();b=fields(points[:3],cached,mat,u,t,policy);fast=time.perf_counter()-start
        np.testing.assert_array_equal(a[0],b[0]);np.testing.assert_array_equal(a[1],b[1])
        for left,right in zip(a[2],b[2]):
            assert left['converged'] and right['converged']
            assert {k:v for k,v in left.items() if k!='seconds'}=={k:v for k,v in right.items() if k!='seconds'}
        rows.append(dict(name=name,unchanged_closest_inside_fields_and_quadrature_reports=True,scalar_seconds=plain,cached_seconds=fast))
    write(OUT/'C3/field_geometry_cache_regression.json',dict(status='PASS',rows=rows,source_hash=digest(HERE/'curved_field_geometry_cache.py'),
        precision_source_hash=digest(ROOT/'source/elastic_bem_unified/elasticbem/precision.py'),
        mesh_source_hash=digest(ROOT/'source/elastic_bem_unified/elasticbem/meshes.py'),
        scope='Geometry-only memoization. Kernels, quadrature, near decisions, tolerances and actual eigenstress evaluation unchanged.'))
    print(rows,flush=True)


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):verify()
