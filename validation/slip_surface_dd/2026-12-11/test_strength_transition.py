import copy,json,math
import numpy as np
import pytest
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.strength_transition import prepare
from elasticbem.constitutive_mc import MCParameters,integrate
from elasticbem.meshes import Mesh
from test_prescribed_plastic import model


def test_strength_weakening_at_fixed_displacement_reuses_only_elastic_matrices():
    v=[[0,0],[1,0],[1,1],[0,1]];m=model(v,[(['u','u'],[0,0])]*4,[v],c=10)
    mesh=Mesh(m['regions'][0]['vertices'],m['regions'][0]['elements'],2,2);epsilon=np.diag([-.001,.001])
    m['regions'][0]['boundary_conditions']=[dict(elements=[e],type=['u','u'],values=(mesh.x[3*e:3*e+3]@epsilon.T).tolist()) for e in range(mesh.ne)]
    problem=PrescribedPlasticProblem(json.loads(json.dumps(m)));regions,_,_,report=problem.solve_path(m['load_steps']);parent=regions[0]['coupled_history']
    before=parent.fingerprint();weaker=copy.deepcopy(m);material=weaker['regions'][0]['material']
    material.update(c=1,phi_deg=math.degrees(math.atan(math.tan(math.pi/6)/10)))
    candidate,history,transition=prepare(problem,parent,weaker)
    assert candidate.A is problem.A and candidate.S is problem.S
    assert not transition['transferred_history_is_accepted_at_new_strength'] and candidate.signature!=problem.signature
    trial=candidate.trial(2,history);accepted=candidate.commit(history,trial)
    independent=integrate(epsilon,MCParameters(E=10000,nu=.3,c=material['c'],phi_deg=material['phi_deg'],zero_psi_tension_apex=True),parent.plastic_states[0],'plane_strain')
    np.testing.assert_allclose(accepted.plastic_states[0].stress,independent.state.stress,atol=1e-7)
    assert parent.fingerprint()==before
    assert trial.report['constitutive_stress_residual']<1e-8
    fresh=PrescribedPlasticProblem(weaker)
    assert candidate.signature==fresh.signature
    assert fresh.restore(accepted.to_dict()).fingerprint()==accepted.fingerprint()
    changed=copy.deepcopy(weaker);changed['regions'][0]['material']['nu']=.2
    with pytest.raises(ValueError,match='identical geometry'):prepare(problem,parent,changed)
    stronger=copy.deepcopy(m);stronger['regions'][0]['material']['c']=20
    with pytest.raises(ValueError,match='only weakens'):prepare(problem,parent,stronger)

def test_nonassociated_continuation_preserves_dilation_tangent_ratio():
    v = [[0, 0], [1, 0], [1, 1], [0, 1]]
    m = model(v, [(["u", "u"], [0, 0])]*4, [v], c=10)
    mat = m["regions"][0]["material"]
    mat.update(psi_deg=10, zero_psi_tension_apex=False)
    problem = PrescribedPlasticProblem(json.loads(json.dumps(m)))
    regions, _, _, report = problem.solve_path(m["load_steps"])
    assert report["converged"]
    parent = regions[0]["coupled_history"]
    target = copy.deepcopy(m)
    params = target["regions"][0]["material"]
    params["c"] /= 2
    for angle in ("phi_deg", "psi_deg"):
        params[angle] = math.degrees(math.atan(math.tan(math.radians(params[angle]))/2))
    weakened, state, _ = prepare(problem, parent, target)
    assert weakened.commit(state, weakened.trial(2, state)).factor == 2
    params["psi_deg"] += 1
    with pytest.raises(ValueError, match="tangent ratio"):
        prepare(problem, parent, target)
