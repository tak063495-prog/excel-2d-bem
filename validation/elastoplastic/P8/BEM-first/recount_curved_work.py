"""Independent saved-tensor work and load-increment recount for curved cells."""
import argparse
import copy
import hashlib
import json
import numpy as np
from relocate_case3 import read,write,digest
from cylinder_geometry_audit import OUT
from compare_refinements import checked_state,physical
from verify_curved_sources import CurvedSector
from elasticbem.benchmarks import cylinder_reference


def main(folder):
    model=read(folder/'input.json');report=read(folder/'report.json');raw=read(folder/'frames.json')['frames']
    assert report['status']=='ACCEPTED_PATH'
    spec=model['regions'][0];m=spec['material'];assert model['state']=='plane_strain' and m['phi_deg']==m['psi_deg']==m.get('gamma',0.)==0.
    states=[checked_state(f) for f in raw];assert states[-1].factors==(.5,.75,.9,1.)
    identity=copy.deepcopy(model);identity.pop('nonlinear',None);identity.pop('load_steps',None)
    signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert all(s.signature==signature and len(s.factors)==i for i,s in enumerate(states))
    assert all(b.factors[:-1]==a.factors for a,b in zip(states,states[1:]))
    cells=[CurvedSector(*s['curved_sector']) for s in spec['plastic_support']];area=np.array([c.measure for c in cells]);assert min(area)>0
    tensors=[(np.array([p.stress for p in s.plastic_states]),np.array([p.plastic_strain for p in s.plastic_states])) for s in states]
    assert not np.any(tensors[0][1])
    values=[float(np.einsum('n,nij,nij->',area,stress,ep-tensors[i][1])) for i,(stress,ep) in enumerate(tensors[1:])]
    np.testing.assert_allclose(values,report['work_increments'],rtol=2e-12,atol=1e-16);total=sum(values)
    np.testing.assert_allclose(total,report['cumulative_work'],rtol=2e-12,atol=1e-16)
    inner=min(c.a for c in cells);outer=max(c.b for c in cells)
    reference=cylinder_reference(np.array([(inner+outer)/2]),model['normal_pressure'],inner=inner,outer=outer,cohesion=m['c'],E=m['E'],nu=m['nu'])
    rp=reference['plastic_radius'];work=2*np.pi*m['c']**2*(1-m['nu']**2)/m['E']*(rp**2*np.log(rp/inner)-(rp**2-inner**2)/2)
    front=max((np.linalg.norm(c.vertices,axis=1).max() for c,s in zip(cells,states[-1].plastic_states) if s.equivalent_plastic_strain>1e-14),default=inner)
    large=checked_state(read(folder/'large_increment_accepted.json'));assert large.signature==signature and large.factors==(.5,1.)
    large_stress=np.array([p.stress for p in large.plastic_states]);large_ep=np.array([p.plastic_strain for p in large.plastic_states])
    lw=values[0]+float(np.einsum('n,nij,nij->',area,large_stress,large_ep-tensors[1][1]))
    np.testing.assert_allclose(lw,report['large_increment']['cumulative_work'],rtol=2e-12,atol=1e-16)
    increment=abs(lw-total)/max(abs(total),1e-30)
    np.testing.assert_allclose(increment,report['large_increment']['relative_work_difference'],rtol=1e-5,atol=1e-12)
    strict=physical(read(folder/'physical.json')+[report['large_increment']['physical']])
    write(folder/'independent_work_recount.json',dict(status='TENSOR_WORK_AND_INCREMENT_RECOUNT_PASS',increments=values,cumulative_work=total,
        closed_form_reference=work,work_relative=abs(total-work)/work,front=front,reference_front=rp,front_relative=abs(front-rp)/rp,
        large_increment_work=lw,increment_sensitivity=increment,strict_physical=strict,input_hash=digest(folder/'input.json'),
        history_hash=digest(folder/'frames.json'),scope='Work, radius and increment evidence only; area field errors and spatial/geometry studies remain separate.'))
    print(folder.name,abs(total-work)/work,abs(front-rp)/rp,increment,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--folder',required=True);args=parser.parse_args();main(OUT/args.folder)
