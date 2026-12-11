import copy
import numpy as np
import pytest
from elasticbem.model import solve_model
from elasticbem.meshes import Mesh
from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.constitutive_mc import MCParameters,integrate


def model(vertices,conditions,supports,*,gamma=0,pressure=(0,0,0),c=1000,phi=30):
    region,_=polygon_region('soil',vertices,conditions,dict(E=10000,nu=.3,model='mohr_coulomb',c=c,phi_deg=phi,psi_deg=0,zero_psi_tension_apex=True),.75)
    region['plastic_support']=[dict(vertices=s) for s in supports]
    region['body_patches']=[dict(polygon=vertices,pressure=pressure,gamma_total=gamma)]
    return dict(dimension=2,state='plane_strain',coupling_mode='prescribed_pressure',regions=[region],equilibrium_compatibility=True,
                solver=dict(backend='dense'),nonlinear=dict(method='prescribed_reduced_lu',maxiter=60,tolerance=1e-12,max_unknowns=2000),load_steps=[.5,1,1.5,2])


def test_saturated_column_load_stages_have_independent_stress_and_displacement():
    v=[[0,0],[2,0],[2,3],[0,3]]
    m=model(v,[(['u','u'],[0,0]),(['u','t'],[0,0]),(['t','t'],[0,-5]),(['u','t'],[0,0])],[v],gamma=20,pressure=(30,0,-10))
    problem=PrescribedPlasticProblem(m);regions,u,t,report=problem.solve_path(m['load_steps'])
    assert report['converged'],report
    state=regions[0]['coupled_history'];stress=state.plastic_states[0].stress
    yy=-5-10*(3-1.5);xx=.3/.7*yy
    np.testing.assert_allclose(stress,np.diag([xx,yy,xx]),atol=1e-5)
    mesh=problem.regions[0]['mesh'];top=np.isclose(mesh.x[:,1],3)
    oed=10000*.7/(1.3*.4)
    np.testing.assert_allclose(u[0][top,1],-60/oed,atol=1e-8)
    assert report['steps'][-1]['relative_force_imbalance']<1e-7
    assert report['load_components']==dict(gravity_and_water=1,surface=1)


def test_nonconvex_elastic_host_preserves_affine_solution():
    v=[[0,0],[2,0],[2,1],[1,1],[1,2],[0,2]]
    triangles=[[[0,0],[2,0],[1,1]],[[2,0],[2,1],[1,1]],[[0,0],[1,1],[0,2]],[[1,1],[1,2],[0,2]]]
    m=model(v,[(['u','u'],[0,0])]*len(v),triangles)
    mesh=Mesh(m['regions'][0]['vertices'],m['regions'][0]['elements'],2,2);epsilon=np.diag([-.0001,-.0002])
    m['regions'][0]['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*e+3]@epsilon.T).tolist()) for e in range(mesh.ne)]
    regions,u,t,report=solve_model(m);assert report['converged'],report
    expected=MCParameters(E=10000,nu=.3,c=1000,phi_deg=30).elastic.stress(np.diag([-.0001,-.0002,0]))
    for point in regions[0]['plastic_states']:np.testing.assert_allclose(point.stress,expected,atol=1e-5)


def test_bulk_tensile_apex_is_solved_with_plastic_sources_and_not_elastic_fields():
    v=[[0,0],[1,0],[1,1],[0,1]];m=model(v,[(['u','u'],[0,0])]*4,[v],c=0)
    mesh=Mesh(m['regions'][0]['vertices'],m['regions'][0]['elements'],2,2);epsilon=np.eye(2)*.001
    m['regions'][0]['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*e+3]@epsilon.T).tolist()) for e in range(mesh.ne)]
    regions,u,t,report=solve_model(m);assert report['converged'],report
    point=regions[0]['plastic_states'][0]
    np.testing.assert_allclose(point.stress,0,atol=1e-6)
    np.testing.assert_allclose(point.plastic_strain[:2,:2],epsilon,atol=1e-8)
    assert regions[0]['plastic_sources']


def test_elastic_correction_recovers_a_failed_newton_factorization(monkeypatch):
    import elasticbem.prescribed_plastic as solver
    v=[[0,0],[1,0],[1,1],[0,1]];m=model(v,[(['u','u'],[0,0])]*4,[v],c=0)
    mesh=Mesh(m['regions'][0]['vertices'],m['regions'][0]['elements'],2,2);epsilon=np.eye(2)*.001
    m['regions'][0]['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*e+3]@epsilon.T).tolist()) for e in range(mesh.ne)]
    original=solver.solve;calls=0
    def fail_first(*args,**kwargs):
        nonlocal calls
        calls+=1
        if calls==1:raise ValueError('Injected Newton factorization failure')
        return original(*args,**kwargs)
    problem=PrescribedPlasticProblem(m);monkeypatch.setattr(solver,'solve',fail_first)
    trial=problem.trial(2,problem.initial_state())
    assert any(c['strategy']=='elastic' for c in trial.report['corrections'])
    assert trial.report['constitutive_stress_residual']<1e-8
    np.testing.assert_allclose(trial.candidate.plastic_states[0].stress,0,atol=1e-7)


def test_prescribed_mode_does_not_enable_generic_unimplemented_paths():
    v=[[0,0],[1,0],[1,1],[0,1]];m=model(v,[(['u','u'],[0,0])]*4,[v])
    from elasticbem.elastoplastic import DenseElastoplasticProblem
    with pytest.raises(ValueError,match='Hydraulic'):DenseElastoplasticProblem(m)
    bad=copy.deepcopy(m);bad['hydraulic_active']=True
    with pytest.raises(ValueError,match='Hydraulic'):PrescribedPlasticProblem(bad)


def test_bonded_column_keeps_total_traction_continuous_across_pressure_jump():
    lower=[[0,0],[2,0],[2,1.5],[0,1.5]];upper=[[0,1.5],[2,1.5],[2,3],[0,3]]
    specs=[];sides=[]
    for k,(v,conditions,pressure) in enumerate([
        (lower,[(['u','u'],[0,0]),(['u','t'],[0,0]),None,(['u','t'],[0,0])],[35,0,-10]),
        (upper,[None,(['u','t'],[0,0]),(['t','t'],[0,-5]),(['u','t'],[0,0])],[30,0,-10])]):
        spec,side=polygon_region('soil'+str(k),v,conditions,dict(E=10000,nu=.3,model='mohr_coulomb',c=1000,phi_deg=30,psi_deg=0),.75)
        spec['plastic_support']=[dict(vertices=v)];spec['body_patches']=[dict(polygon=v,pressure=pressure,gamma_total=20)]
        specs.append(spec);sides.append(side)
    m=dict(dimension=2,state='plane_strain',coupling_mode='prescribed_pressure',regions=specs,
           interfaces=[dict(region_a='soil0',region_b='soil1',elements_a=sides[0][2],elements_b=sides[1][0][::-1])],
           solver=dict(backend='dense'),equilibrium_compatibility=True,nonlinear=dict(method='prescribed_reduced_lu'),load_steps=[1,2])
    regions,u,t,report=solve_model(m);assert report['converged'],report
    for k,yy in enumerate([-22.5,-12.5]):np.testing.assert_allclose(regions[k]['plastic_states'][0].stress,np.diag([.3/.7*yy,yy,.3/.7*yy]),atol=1e-5)
    assert report['interface_traction_imbalance_max']<1e-8
    assert report['interface_effective_traction_jump_max']==pytest.approx(5,abs=1e-6)


def test_support_partition_retains_small_real_host_corner_and_rejects_overlap():
    import triangle
    from elasticbem.model import build
    v=[[0,0],[2,0],[2,1],[1,1+1e-8],[0,1]]
    mesh=triangle.triangulate(dict(vertices=v,segments=[[0,1],[1,2],[2,3],[3,4],[4,0]]),'p')
    supports=[dict(vertices=mesh['vertices'][t].tolist()) for t in mesh['triangles']]
    m=model(v,[(['u','u'],[0,0])]*5,[])
    for spec in m['regions']:spec['material']['model']='elastic'
    regions,_,_=build(m,body_patches_allowed=True)
    instance=PrescribedPlasticProblem.__new__(PrescribedPlasticProblem)
    cells=instance._support_cells(regions[0],supports)
    assert sum(c.measure for c in cells)==pytest.approx(2.00000001,abs=1e-13)
    with pytest.raises(ValueError,match='overlap'):instance._support_cells(regions[0],supports+[supports[0]])
