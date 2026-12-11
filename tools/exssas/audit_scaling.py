"""Exact uniform-E scaling, followed by fresh BEM assembly and certification.

This is a scaling/replay audit, not a new nonlinear load path or a minimum-Fs
search. It requires zero prescribed displacement and an unchanged small-strain
model, pressure, load, strength and flow law.
"""
import argparse,json,math,time
from pathlib import Path
import numpy as np
from elasticbem.prescribed_plastic import PrescribedPlasticProblem
from elasticbem.constitutive_mc import PlasticState
from elasticbem.elastoplastic import CoupledState
from elasticbem.precision import json_safe


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('baseline',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--multiplier',type=float,required=True);a=p.parse_args()
    if not math.isfinite(a.multiplier) or a.multiplier<=0:raise ValueError('Positive finite uniform E multiplier required')
    a.out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    record=json.loads((a.baseline/'result.json').read_text(encoding='utf-8-sig'));data=record['accepted_state']
    if not record['status'].startswith('CONVERGED_') or data['factors'][-1]!=2:raise ValueError('Complete accepted baseline required')
    old=CoupledState(data['signature'],data['boundary_unknown'],tuple(PlasticState.from_dict(s) for s in data['plastic_states']),tuple(data['factors']))
    if old.fingerprint()!=data['fingerprint']:raise ValueError('Baseline history checksum mismatch')
    model=json.loads((a.baseline/'model.json').read_text())
    for region in model['regions']:region['material']['E']*=a.multiplier
    problem=PrescribedPlasticProblem(model)
    if any(np.any(u) for u in problem.surface_u):raise ValueError('Uniform E scaling requires zero prescribed displacement')
    s=a.multiplier
    local=tuple(PlasticState(p.strain/s,p.plastic_strain/s,p.stress,p.equivalent_plastic_strain/s,p.step) for p in old.plastic_states)
    candidate=CoupledState(problem.signature,old.boundary_unknown/s,local,old.factors)
    accepted=problem.restore(candidate.to_dict());checks=problem.certify(accepted)
    u,t=problem.boundary_fields(accepted)
    result=dict(status='AUDITED_UNIFORM_E_SCALING',multiplier=s,source_sha256=record['source_sha256'],
                baseline_strength_factor=record['strength_factor'],flow_model=record.get('flow_model','direct'),
                interpretation='Exact uniform-stiffness scaling plus fresh assembly and independent physical checks; not an independent nonlinear solve or a minimum-Fs search.',
                maximum_boundary_displacement_m=max(float(np.max(np.linalg.norm(v,axis=1))) for v in u),
                stored_stress_change_by_construction_kPa=max(float(np.max(abs(a.stress-b.stress))) for a,b in zip(accepted.plastic_states,old.plastic_states)),
                checks=checks,seconds=time.perf_counter()-start)
    (a.out/'result.json').write_text(json.dumps(json_safe(result),indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'}))


if __name__=='__main__':main()
