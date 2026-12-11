"""Independent cone reconstruction for the opt-in zero-psi c=0 completion."""
import numpy as np
import pytest
from elasticbem.constitutive_mc import MCParameters,ConstitutiveError,integrate,vector,tensor


def compliance(s,E,nu):return (1+nu)/E*s-nu/E*np.trace(s)*np.eye(3)


def test_legacy_tensile_trial_stays_rejected_and_opt_in_has_exact_zero_stress():
    p=MCParameters(E=10000,nu=.3,c=0,phi_deg=30,psi_deg=0)
    e=compliance(np.eye(3)*5,p.E,p.nu)
    with pytest.raises(ConstitutiveError,match='No admissible'):integrate(e,p)
    completed=MCParameters(E=10000,nu=.3,c=0,phi_deg=30,psi_deg=0,zero_psi_tension_apex=True)
    result=integrate(e,completed)
    np.testing.assert_allclose(result.state.stress,0,atol=1e-12)
    np.testing.assert_allclose(result.state.plastic_strain,e,atol=1e-13)
    np.testing.assert_allclose(result.tangent,0,atol=1e-12)
    assert result.report['branch']=='zero_psi_tension_apex'


@pytest.mark.parametrize('E,nu',[(5000,.3),(10000,.2),(10000,.3),(10000,.4),(20000,.3)])
def test_random_apex_cone_reconstructs_strain_and_rotates(E,nu):
    rng=np.random.default_rng(733);p=MCParameters(E=E,nu=nu,c=0,phi_deg=30,psi_deg=0,zero_psi_tension_apex=True)
    # All shear rays are isochoric; the additional associated cap ray is I.
    rays=np.array([np.eye(3)[i]-np.eye(3)[j] for i in range(3) for j in range(3) if i!=j]+[np.ones(3)])
    for _ in range(12):
        q,_=np.linalg.qr(rng.normal(size=(3,3)));principal=np.sort(rng.uniform(-10,30,3))[::-1]
        principal+=max(0,5-np.mean(principal));stress=q@np.diag(principal)@q.T;e=compliance(stress,E,nu)
        result=integrate(e,p);rotation=np.linalg.eigh(stress)[1][:,::-1]
        reconstructed=rotation@np.diag(rays.T@result.multipliers)@rotation.T
        np.testing.assert_allclose(reconstructed,result.state.plastic_strain,atol=1e-11)
        np.testing.assert_allclose(result.state.stress,0,atol=1e-10)
        # Directional differences are independent of the spectral tangent code.
        direction=tensor(rng.normal(size=6));h=1e-8
        difference=(integrate(e+h*direction,p).state.stress-integrate(e-h*direction,p).state.stress)/(2*h)
        np.testing.assert_allclose(vector(difference),result.tangent@vector(direction),atol=1e-6)


def test_completion_requires_zero_dilation_and_supported_kinematics():
    with pytest.raises(ValueError,match='psi=0'):MCParameters(psi_deg=5,zero_psi_tension_apex=True)
    p=MCParameters(c=0,zero_psi_tension_apex=True)
    with pytest.raises(ValueError,match='plane strain'):integrate(np.zeros((2,2)),p,state='plane_stress')
