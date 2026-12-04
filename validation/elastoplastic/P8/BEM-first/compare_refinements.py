"""Compare identical off-node load histories and recount cylinder work from accepted tensors."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import bisect
from refine_corner import HERE,ROOT
from elasticbem.constitutive_mc import MCParameters,PlasticState
from elasticbem.elastoplastic import CoupledState
from elasticbem.strength_reduction import SRMFrame,SRMState


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def checked_state(frame):
    gp=tuple(PlasticState.from_dict(s) for s in frame['plastic_states'])
    state=CoupledState(frame['signature'],frame['boundary_unknown'],gp,tuple(frame['factors']))
    assert state.fingerprint()==frame['fingerprint'] and all(s.step==len(state.factors) for s in gp)
    return state


def verify_srm(folder):
    data=read(folder/'accepted.json')
    frames=tuple(SRMFrame(f['strength_factor'],f['kind'],checked_state(f['coupled'])) for f in data['frames'])
    assert SRMState(data['signature'],frames).fingerprint()==data['fingerprint']
    return frames


def physical(steps):
    limits={'boundary_residual':1e-8,'constitutive_stress_residual':1e-8,'local_state_residual':1e-8,'relative_force_imbalance':1e-7}
    if not steps or not all(step['converged'] and step['parent_preserved'] for step in steps):
        raise ValueError('A comparison requires physically accepted steps.')
    if any(not 0<=s[k]<=limit for s in steps for k,limit in limits.items()):
        raise ValueError('Reported physical checks exceed the phase limits.')
    final=[s['residual_history'][-1] for s in steps]
    if not all(0<=value<=1e-12 for value in final):raise ValueError('Nonlinear root threshold exceeded.')
    return dict(maximum_final_nonlinear_residual=max(final),**{key:max(s[key] for s in steps) for key in limits})


def yield_witness(frames,points,material):
    worst={'relative_excess':-1.}
    for frame in frames:
        F=frame['strength_factor']
        phi=np.rad2deg(np.arctan(np.tan(np.deg2rad(material['phi_deg']))/F))
        par=MCParameters(material['E'],material['nu'],material['c']/F,phi,material.get('psi_deg',0.))
        stress=np.array(frame['stress'])
        principal=np.linalg.eigvalsh(stress)[:,::-1]
        excess=np.maximum(0.,np.max(principal@par.yield_normals.T-par.intercept,axis=1))
        scale=np.maximum(max(1.,par.c),np.linalg.norm(stress,axis=(1,2)))
        relative=excess/scale
        assert np.all(relative<=np.asarray(frame['relative_errors'])+1e-12)
        i=int(np.argmax(relative))
        if relative[i]>worst['relative_excess']:
            worst=dict(relative_excess=float(relative[i]),excess_kPa=float(excess[i]),point=points[i],step=frame['step'],
                       F=F,gravity=frame['gravity_load_factor'])
    return worst


def compare_case(root,case,label,allow_short=False):
    before=root/f'Case{case}-baseline-verified'
    folder=root/f'Case{case}-{label}'
    after=folder/'holdout'
    verified=verify_srm(folder)
    a,b=(read(path/'frames.json') for path in (before,after))
    reports=[read(path/'report.json') for path in (before,after)]
    for directory in (before,after):
        provenance=read(directory/'provenance.json')
        model_dir=ROOT/Path(provenance['input_folder'].replace('\\','/'))
        expected=folder if directory==after else (HERE.parent/'Case3_typed_continuation' if case==3 else HERE/'B1'/f'Case{case}_aligned_h05')
        if model_dir.resolve()!=expected.resolve():raise ValueError('Monitor references the wrong accepted model.')
        assert set(provenance['input_hashes'])=={'input.json','accepted.json'}
        for name,expected in provenance['input_hashes'].items():
            assert hashlib.sha256((model_dir/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==expected
    path=lambda rows:[(f['strength_factor'],f['gravity_load_factor']) for f in rows]
    full_count=len(a)
    if len(b)!=len(a):
        if not (allow_short and 0<len(b)<len(a) and (folder/'failure.json').is_file()):
            raise ValueError('Missing frames in a comparison that requires the complete reference path.')
        assert read(folder/'failure.json')['accepted_frames']==len(b)
    assert path(a[:len(b)])==path(b) and reports[0]['points']==reports[1]['points']
    assert path(b)==[(f.strength_factor,f.coupled.factor) for f in verified[1:]]
    assert len(b)==reports[1]['replayed_frames'] and reports[1]['complete_accepted_path_replayed']
    assert all(r['parent_preserved'] and r['Fs'] is None for r in reports)
    complete_errors=[np.array([f['relative_errors'] for f in frames]) for frames in (a,b)]
    assert all(np.isfinite(v).all() and np.all(v>=0) for v in complete_errors)
    assert all(abs(x.max()-r['maximum_relative_error'])<1e-12 for x,r in zip(complete_errors,reports))
    errors=[x[:len(b)] for x in complete_errors]
    checks=read(folder/'physical.json')
    assert [(r['strength_factor'],r['gravity_load_factor']) for r in checks]==path(b)
    material=read(folder/'input.json')['regions'][0]['material']
    return dict(case=case,load_prefix=path(b),reference_frames=full_count,full_reference_prefix=len(b)==full_count,
                points=len(reports[1]['points']),supports=read(folder/'partition.json')['cells'],
                corner_before=float(errors[0][:,:3].max()),corner_after=float(errors[1][:,:3].max()),
                all_before=float(errors[0].max()),all_after=float(errors[1].max()),
                per_frame_before=errors[0].max(axis=1).tolist(),per_frame_after=errors[1].max(axis=1).tolist(),
                direct_yield_witness=yield_witness(b,reports[1]['points'],material),
                maximum_physical_checks=physical([r['physical_checks'] for r in checks]),Fs=None)


def recount_cylinder(folder):
    report=read(folder/'report.json')
    assert report['status']=='COMPLETED_EQUILIBRIA_ONLY'
    steps=read(folder/'frames.json')['frames']
    model=read(folder/'input.json')
    cells=model['regions'][0]['plastic_support']
    areas=[]
    for c in cells:
        vertices=np.array(c['vertices'])-c['vertices'][0]
        x,y=vertices.T
        areas.append(.5*(x@np.roll(y,-1)-y@np.roll(x,-1)))
    assert min(areas)>0 and len(steps)==5
    tensors=[]
    for i,f in enumerate(steps):
        state=checked_state(f);gp=state.plastic_states
        assert len(gp)==len(cells) and len(state.factors)==i
        if i:assert f['factors'][:-1]==steps[i-1]['factors']
        tensors.append((np.stack([s.stress for s in gp]),np.stack([s.plastic_strain for s in gp])))
    assert not np.any(tensors[0][1]) and steps[-1]['factors']==[.5,.75,.9,1.]
    values=[float(np.einsum('n,nij,nij->',areas,s,ep-tensors[i][1])) for i,(s,ep) in enumerate(tensors[1:])]
    logged=read(folder/'work_history.json')['steps']
    np.testing.assert_allclose(values,[r['increment'] for r in logged],rtol=2e-12,atol=1e-17)
    m=report['mechanism'];reference=m['reference_plastic_work'];total=sum(values)
    material=model['regions'][0]['material']
    assert model['state']=='plane_strain' and material['phi_deg']==material['psi_deg']==0
    c,E,nu=(material[k] for k in ('c','E','nu'))
    radii=np.concatenate([np.linalg.norm(cell['vertices'],axis=1) for cell in cells])
    inner,outer=radii.min(),radii.max()
    traction=model['regions'][0]['boundary_conditions']
    pressure=max(np.linalg.norm(bc['values'],axis=-1).max() for bc in traction if bc['type']==['t','t'])
    front=bisect(lambda r:2*c*np.log(r/inner)+c*(1-r*r/(outer*outer))-pressure,inner,outer,xtol=1e-14)
    # At a radius r in the plastic annulus, eps_p,theta equals
    # 2c(1-nu²)/E * (front²/r²-1). Integrate 2c*eps_p,theta over the quarter annulus.
    closed=2*np.pi*c*c*(1-nu**2)/E*(front**2*np.log(front/inner)-(front**2-inner**2)/2)
    np.testing.assert_allclose(reference,closed,atol=1e-15,rtol=1e-11)
    error=abs(total-reference)/reference
    assert abs(error-m['work_relative_error'])<1e-12
    large=checked_state(read(folder/'large_increment_accepted.json'))
    assert large.factors==(.5,1.) and large.signature==steps[1]['signature']
    large_stress=np.stack([s.stress for s in large.plastic_states])
    large_ep=np.stack([s.plastic_strain for s in large.plastic_states])
    large_work=values[0]+float(np.einsum('n,nij,nij->',areas,large_stress,large_ep-tensors[1][1]))
    sensitivity=abs(large_work-total)/abs(total)
    assert abs(sensitivity-report['increment_comparison']['plastic_dissipation'])<1e-12
    return dict(supports=len(cells),angular=read(folder/'refinement.json')['angular'],increments=values,cumulative=total,
                reference=reference,closed_form_reference=closed,relative_error=error,stress_error=report['detail']['stress_relative_error'],
                displacement_error=report['detail']['displacement_relative_error'],front_error=m['radius_relative_error'],
                increment_sensitivity=report['increment_comparison']['plastic_dissipation'],
                maximum_physical_checks=physical(report['steps']+[report['increment_comparison']['large_increment_physical_checks']]))


def cylinder_field_difference(coarse,fine):
    a,b=[read(folder/'report.json')['detail'] for folder in (coarse,fine)]
    assert a['points']==b['points']
    result={}
    for key in ('displacement','stress'):
        first,second=(np.array(d[key]) for d in (a,b))
        assert np.isfinite(first).all() and np.isfinite(second).all() and np.linalg.norm(second)>0
        result[key]=float(np.linalg.norm(first-second)/np.linalg.norm(second))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--case-label',default='corrected-L5')
    p.add_argument('--include-short-prefix',action='store_true')
    p.add_argument('--cylinder',default='cylinder32-corrected');p.add_argument('--out',required=True,type=Path)
    args=p.parse_args();root=HERE/'refinement'
    gate=read(HERE.parent/'gate_status.json')
    result=dict(cylinder=recount_cylinder(root/args.cylinder),slopes=[compare_case(root,i,args.case_label,args.include_short_prefix) for i in range(1,5)],
                tolerance=.01,scope='Finite points and matched load prefix only.',P8=gate['status'],main_merge_allowed=gate['main_merge_allowed'])
    result['cylinder']['difference_from_accepted_768_point_baseline']=cylinder_field_difference(HERE/'B0/cylinder_incremental_dissipation',root/args.cylinder)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
