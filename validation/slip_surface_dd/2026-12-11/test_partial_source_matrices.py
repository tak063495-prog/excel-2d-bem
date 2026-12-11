import numpy as np
from elasticbem.material import Material
from elasticbem.plastic_support import SupportCell
import elasticbem.plastic_matrices as matrices


def test_only_failed_analytic_targets_use_adaptive_integration(monkeypatch):
    cell=SupportCell([[0,0],[1,0],[0,1]]);mat=Material(E=10000,nu=.3,dimension=2)
    points=np.array([[2,2],[3,4],[5,3]])
    reference=matrices.constant_source_matrices(points,cell,mat,[0,1,2,3],gradient=True)
    original=matrices.line_potential
    def pessimistic(*args,**kwargs):
        u,du,ub,gb=original(*args,**kwargs)
        ub=ub.copy();ub[1]=1
        return u,du,ub,gb
    monkeypatch.setattr(matrices,'line_potential',pessimistic)
    u,e,reports=matrices.constant_source_matrices(points,cell,mat,[0,1,2,3],gradient=True)
    assert ['method' in report for report in reports]==[True,False,True]
    assert all(report['converged'] for report in reports)
    np.testing.assert_allclose(u,reference[0],atol=1e-12,rtol=1e-10)
    np.testing.assert_allclose(e,reference[1],atol=1e-12,rtol=1e-10)
