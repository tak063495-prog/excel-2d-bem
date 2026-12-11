import numpy as np
import pytest
from elasticbem.constitutive_mc import MCParameters,PlasticState,integrate


@pytest.mark.parametrize('state',['three_dimensional','plane_strain'])
@pytest.mark.parametrize('c,psi,apex',[(0,0,True),(10,0,False),(10,30,False)])
def test_residual_only_updates_keep_exact_accepted_history(state,c,psi,apex):
    p=MCParameters(E=10000,nu=.3,c=c,phi_deg=30,psi_deg=psi,zero_psi_tension_apex=apex)
    full=fast=PlasticState();d=3 if state=='three_dimensional' else 2
    for compression,shear in [(-.001,.0001),(-.002,.002),(-.001,.001),(-.003,-.003)]:
        strain=np.eye(d)*compression;strain[0,1]=strain[1,0]=shear
        reference=integrate(strain,p,full,state);trial=integrate(strain,p,fast,state,need_tangent=False)
        assert reference.state.fingerprint()==trial.state.fingerprint()
        np.testing.assert_array_equal(reference.multipliers,trial.multipliers)
        assert reference.active_faces==trial.active_faces and trial.tangent is None
        assert not trial.report['tangent_computed']
        full=reference.state;fast=trial.state
    for array in [p.principal_C,p.yield_normals,p.flow_normals]:
        with pytest.raises(ValueError):array.flat[0]=99
