"""Curved far-field batching against archived stricter scalar evaluations."""
import numpy as np
from cylinder_geometry_audit import OUT
from relocate_case3 import read,write,digest
from curved_pressure_control import correction
from elasticbem.meshes import Mesh
from elasticbem.material import Material
from elasticbem.precision import fields,QuadraturePolicy


def main():
    folder=OUT/'C2/quadratic_exact_pressure_a40_axis0.02_p1';model=read(folder/'input.json')
    spec=model['regions'][0];mesh=Mesh(spec['vertices'],spec['elements'],2,2);m=spec['material'];mat=Material(m['E'],m['nu'],2,'plane_strain')
    boundary=read(folder/'boundary_fields.json');old=read(folder/'field_samples.json');ids=[0,12,24,25,40,59]
    points=np.array(old['points'])[ids];u=np.array(boundary['u']);t=np.array(boundary['t']);nodal=np.zeros_like(mesh.x)
    for bc in spec['boundary_conditions']:
        if bc['type']==['t','t']:
            for e in bc['elements']:nodal[3*e:3*(e+1)]=bc['values']
    uv,stress,report=fields(points,mesh,mat,u,t,QuadraturePolicy(displacement_tol=1e-9,stress_tol=1e-4,max_points=2000000,batch_far_2d=True))
    assert all(r['converged'] for r in report)
    for i,x in enumerate(points):
        value,_=correction(mesh,mat,x,nodal,True,pressure=1.)
        uv[i]+=value[:2];g=value[2:].reshape(2,2);stress[i]+=mat.stress((g+g.T)/2)
    refu=np.array(old['u'])[ids];refs=np.array(old['stress'])[ids]
    np.testing.assert_allclose(uv,refu,rtol=1e-10,atol=1e-13)
    np.testing.assert_allclose(stress,refs,rtol=1e-10,atol=1e-9)
    write(OUT/'C2/curved_boundary_batch_regression.json',dict(status='PASS',points=points.tolist(),
        stress_difference=float(np.max(abs(stress-refs))),displacement_difference=float(np.max(abs(uv-refu))),
        scalar_reference_hash=digest(folder/'field_samples.json'),boundary_hash=digest(folder/'boundary_fields.json'),
        scope='Fresh batched evaluation versus archived serial fields at identical geometry, boundary values, points and physical tolerances.'))


if __name__=='__main__':
    from threadpoolctl import threadpool_limits
    with threadpool_limits(1):main()
