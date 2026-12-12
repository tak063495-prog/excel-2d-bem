"""Trial-only strength weakening at unchanged full load and support partition.

Elastic matrices may be shared because geometry, E/nu, pressure and loads are
identical. Transferred history is not certified at the new strength: only the
new nonlinear trial can become an accepted state. No failed trial mutates the
previous problem or its accepted material history.
"""
import copy,hashlib,json,math
from .prescribed_plastic import PrescribedPlasticProblem
from .constitutive_mc import MCParameters
from .elastoplastic import CoupledState
from .precision import json_safe


def _fixed(model):
    result=copy.deepcopy(model)
    for key in ['load_steps','nonlinear']:result.pop(key,None)
    for region in result['regions']:
        for key in ['c','phi_deg','psi_deg']:region['material'].pop(key,None)
    return json_safe(result)


def prepare(problem,parent,model):
    if not isinstance(problem,PrescribedPlasticProblem):raise ValueError('Prescribed-pressure plastic problem required')
    problem._check_parent(parent)
    if parent.factor!=2:raise ValueError('Complete gravity, water and surcharge before weakening strength')
    if _fixed(problem.model)!=_fixed(model):raise ValueError('Strength continuation requires identical geometry, supports, E/nu, pressure, loads and solver budget')
    controls=lambda m:{k:v for k,v in m.get('nonlinear',{}).items() if k!='method'}
    if controls(problem.model)!=controls(model):raise ValueError('Keep the numerical acceptance controls during strength continuation')
    before=parent.fingerprint();old_checks=problem.certify(parent)
    if max(old_checks['boundary_residual'],old_checks['constitutive_stress_residual'],old_checks['local_state_residual'])>1e-8 or old_checks['relative_force_imbalance']>1e-7:
        raise ValueError('Previous strength state did not pass independent physical checks')
    for old,new in zip(problem.model['regions'],model['regions']):
        a,b=old['material'],new['material']
        if b['c']>a['c']+1e-12 or b['phi_deg']>a['phi_deg']+1e-12:raise ValueError('Continuation only weakens c and friction')
        zero=a.get('psi_deg',0)==b.get('psi_deg',0)==0
        associated=abs(a.get('psi_deg',0)-a['phi_deg'])<1e-12 and abs(b.get('psi_deg',0)-b['phi_deg'])<1e-12
        def dilation_ratio(material):
            return math.tan(math.radians(material['psi_deg']))/math.tan(math.radians(material['phi_deg']))
        proportional = (0 < b.get('psi_deg', 0) <= b['phi_deg'] and
                        0 < a.get('psi_deg', 0) <= a['phi_deg'] and
                        math.isclose(dilation_ratio(a), dilation_ratio(b), rel_tol=1e-10, abs_tol=1e-13))
        if not (zero or associated or proportional):
            raise ValueError('Keep the tangent ratio of dilation to friction during weakening')
    candidate=copy.copy(problem);candidate.model=copy.deepcopy(model)
    candidate.model.setdefault('nonlinear',{})['method']='reduced_lu'
    candidate.regions=[dict(r,spec=s) for r,s in zip(problem.regions,candidate.model['regions'])]
    parameters=[]
    for region in candidate.model['regions']:
        m=region['material'];parameters.append(MCParameters(m['E'],m['nu'],m['c'],m['phi_deg'],m.get('psi_deg',0),m.get('tensile_strength'),m.get('zero_psi_tension_apex',False)))
    candidate.bindings=[(k,cell,parameters[k]) for k,cell,_ in problem.bindings]
    candidate.body_checks=list(problem.body_checks);candidate._body_cache=dict(problem._body_cache)
    identity=copy.deepcopy(candidate.model)
    for key in ['load_steps','nonlinear']:identity.pop(key,None)
    candidate.signature=hashlib.sha256(json.dumps(json_safe(identity),sort_keys=True,separators=(',',':')).encode()).hexdigest()
    trial_parent=CoupledState(candidate.signature,parent.boundary_unknown,parent.plastic_states,parent.factors)
    assert parent.fingerprint()==before
    return candidate,trial_parent,dict(previous_signature=problem.signature,current_signature=candidate.signature,
        previous_fingerprint=before,transferred_history_is_accepted_at_new_strength=False,
        load_unchanged=True,elastic_matrices_reused=True,previous_checks=old_checks)
