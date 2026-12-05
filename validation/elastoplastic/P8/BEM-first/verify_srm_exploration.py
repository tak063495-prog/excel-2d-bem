"""Check identical fixed-point replays, strict equilibria and failed parents."""
import numpy as np
from relocate_case3 import HERE,ROOT,read,write,digest
from compare_refinements import verify_srm,physical
from elasticbem.elastoplastic import CoupledState
from elasticbem.strength_reduction import SRMState,SRMFrame
from elasticbem.constitutive_mc import PlasticState


def checked_srm(raw):
    states=[]
    for i,frame in enumerate(raw['frames']):
        c=frame['coupled'];s=CoupledState(c['signature'],c['boundary_unknown'],tuple(PlasticState.from_dict(p) for p in c['plastic_states']),tuple(c['factors']))
        assert s.fingerprint()==c['fingerprint'] and len(s.factors)==i and all(p.step==i for p in s.plastic_states)
        if states:assert s.signature==states[-1].coupled.signature and s.factors[:-1]==states[-1].coupled.factors
        states.append(SRMFrame(frame['strength_factor'],frame['kind'],s))
    srm=SRMState(raw['signature'],tuple(states));assert srm.fingerprint()==raw['fingerprint'];return srm


def main():
    original=HERE/'refinement/Case3-corrected-L5';fine=HERE/'refinement/Case3-uniform-L1'
    old=verify_srm(original);new=verify_srm(fine);path=lambda states:[(s.strength_factor,s.coupled.factor) for s in states]
    assert path(old)==path(new)
    models=[read(p/'input.json') for p in (original,fine)]
    assert models[0]['regions'][0]['material']==models[1]['regions'][0]['material']
    reports=[read(p/'holdout/report.json') for p in (original,fine)];fields=[read(p/'holdout/frames.json') for p in (original,fine)]
    assert reports[0]['points']==reports[1]['points'] and len(reports[0]['points'])==50
    for folder,report,frames in zip((original,fine),reports,fields):
        assert report['complete_accepted_path_replayed'] and report['replayed_frames']==len(new)-1 and report['Fs'] is None and report['parent_preserved']
        provenance=read(folder/'holdout/provenance.json')
        assert (ROOT/provenance['input_folder']).resolve()==folder.resolve()
        assert provenance['input_hashes']=={n:digest(folder/n) for n in ('input.json','accepted.json')}
        errors=np.array([f['relative_errors'] for f in frames]);assert np.isfinite(errors).all() and errors.min()>=0
        np.testing.assert_allclose(errors.max(),report['maximum_relative_error'],rtol=0,atol=1e-14)
    strict=physical([r['physical_checks'] for r in read(fine/'physical.json')])
    base=HERE/'srm_acceptance_v2/branch_trials/Case3-corrected-L5';parent=read(base/'accepted.json')
    retry=base/'complementarity_retry';candidate=read(retry/'candidate.json');checked_srm(parent);checked_srm(candidate)
    assert candidate['frames'][:-1]==parent['frames']
    result=read(retry/'report.json');detail=result['detail'];assert result['Fs'] is None and result['parent_preserved'] and detail['parent_preserved']
    assert 0<=detail['maximum_complementarity_residual']<=1e-12 and 0<=detail['maximum_original_return_residual']<=1e-12
    checks=detail['physical_checks']
    for key,limit in [('boundary_residual',1e-8),('constitutive_stress_residual',1e-8),('local_state_residual',1e-8),('relative_force_imbalance',1e-7)]:
        assert np.isfinite(checks[key]) and 0<=checks[key]<=limit
    failures=[]
    for label in ('direct_strength_control','active_strength_control'):
        r=read(base/label/'report.json');assert r['parent_F']==parent['frames'][-1]['strength_factor']
        assert all(row['status']=='UNDETERMINED' and row['parent_preserved'] and row['Fs'] is None for row in r['rows'])
        failures.append(dict(label=label,codes=[row['code'] for row in r['rows']]))
        if label=='direct_strength_control':assert any(abs(row['F']-result['F'])<1e-14 for row in r['rows'])
    write(base.parent/'exploration_regression.json',dict(status='PASS',same_physical_load_path=path(new),same_fixed50_points=True,
        original_independent_maximum=reports[0]['maximum_relative_error'],uniform_independent_maximum=reports[1]['maximum_relative_error'],
        fine_strict_physical=strict,failures=failures,complementarity_equilibrium_F=result['F'],
        complementarity_original_return_residual=detail['maximum_original_return_residual'],Fs=None,
        scope='Numerical stopping is not collapse: another certified formulation found an equilibrium beyond the stopped iterate. Global spatial/limit/Fs criteria remain unresolved.'))
    print('SRM exploration regression PASS',reports[1]['maximum_relative_error'],result['F'],flush=True)


if __name__=='__main__':main()
