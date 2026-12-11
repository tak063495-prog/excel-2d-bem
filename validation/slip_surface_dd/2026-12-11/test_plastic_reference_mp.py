import numpy as np
from elasticbem.plastic_support import SupportCell,PolynomialStress
from elasticbem.material import Material
from elasticbem.analytic_sources2d import constant_source_displacement
from elasticbem.plastic_reference_mp import displacement


def test_independent_mp_weak_kernel_matches_faces_vertices_and_exterior():
    cell=SupportCell([[0,0],[2,0],[.3,1.3]])
    p=PolynomialStress(cell.center,{(0,0):np.array([[10.,2,0],[2,5,0],[0,0,3]])})
    mat=Material(E=10000,nu=.3,dimension=2)
    points=np.array([[.2,0],[1.,1.],[0,0]])
    actual,report=displacement(points,cell,p,mat)
    expected,_=constant_source_displacement(points,cell,p,mat)
    np.testing.assert_allclose(actual,expected,atol=1e-13)
    assert report['last_change_m']<1e-14
