import numpy as np
import pytest
from elasticbem.material import Material
from elasticbem.meshes import Mesh
from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.interior_maps import BoundaryStrainMap


@pytest.mark.parametrize('distance',[.02,.00002])
def test_high_precision_fallback_preserves_known_affine_strain_near_boundary(distance):
    v=[[100,10],[102,10],[102,13],[100,13]]
    spec,_=polygon_region('box',v,[(['u','u'],[0,0])]*4,dict(E=10000,nu=.3),3)
    mesh=Mesh(spec['vertices'],spec['elements'],2,2);mat=Material(E=10000,nu=.3,dimension=2)
    epsilon=np.array([[-.001,.0002],[.0002,-.002]]);u=(mesh.x-[100,10])@epsilon.T
    stress=mat.stress(epsilon);t=mesh.normal@stress[:2,:2].T
    mapping=BoundaryStrainMap([[101,10+distance]],mesh,mat,u_scale=68,t_scale=30000,stress_tol=1e-7,max_levels=3,high_precision_fallback=True)
    assert any(e['method']=='mp_gauss_50_digits' for e in mapping.reports[0]['elements'])
    np.testing.assert_allclose(mapping.apply(u,t),[epsilon[0,0],epsilon[1,1],epsilon[0,1]],atol=1e-11)
    assert all(e['maximum_column_stress_change_kPa']<=1e-7 for e in mapping.reports[0]['elements'])
