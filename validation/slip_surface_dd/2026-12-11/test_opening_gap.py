"""A displacement-controlled separation has a known positive physical gap."""
import numpy as np
from scipy.optimize import root
from test_layered_contact import column
from elasticbem.slip_surface_dd.contact import ClosedInterface,Coulomb
from elasticbem.slip_surface_dd.opening import OpeningInterface
from elasticbem.slip_surface_dd.bounded_contact import candidate


def test_pulling_upper_body_opens_contact_without_tensile_traction():
    model=column(gamma=0)
    for bc in model['regions'][-1]['boundary_conditions']:
        if bc['values']==[0,-5]:bc.update(type=['u','u'],values=[0,.001])
    closed=ClosedInterface(model,backend='dense');opening=OpeningInterface(closed)
    law=Coulomb(0,.5);n=closed.count;zero=np.zeros(n)
    residual=lambda x:opening.residual(law,zero,zero,x[:n],x[n:],1)
    jacobian=lambda x:opening.residual(law,zero,zero,x[:n],x[n:],1,True)[1]
    solved=root(residual,np.zeros(2*n),jac=jacobian,tol=1e-11)
    result,gap=opening.finish(law,zero,zero,solved.x,1)
    assert result.report['converged'],result.report
    np.testing.assert_allclose(gap,.001,atol=1e-9)
    np.testing.assert_allclose(result.traction[0],0,atol=1e-6)
    for u in result.displacement[1:]:np.testing.assert_allclose(u,np.tile([0,.001],(len(u),1)),atol=1e-9)
    state,info=candidate(opening,law,zero,zero,1)
    assert state is not None and not info['collapse_proven']
    checked,checked_gap=opening.finish(law,zero,zero,state,1)
    assert checked.report['converged']
    np.testing.assert_allclose(checked_gap,.001,atol=1e-9)
    state,info=candidate(opening,law,zero,zero,1,jump_bound=1e-6)
    assert state is None and not info['collapse_proven']
