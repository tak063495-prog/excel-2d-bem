"""Connected histories, exact-parent retries and nonnegative plastic work."""
import copy
import hashlib
import json
import numpy as np
from relocate_case3 import HERE,read,write,digest
from verify_srm_exploration import checked_srm
from elasticbem.plastic_support import SupportCell
from elasticbem.benchmark_history import plastic_work_increment


def main(case=None):
    base=HERE/'srm_acceptance_v2/branch_trials';rows=[]
    names=[f'Case{case}-corrected-L5-complementarity' for case in (1,2,4)]+['Case3-corrected-L5/complementarity_connected']
    if case is not None:names=['Case3-corrected-L5/complementarity_connected' if case==3 else f'Case{case}-corrected-L5-complementarity']
    for name in names:
        folder=base/name;report=read(folder/'report.json');seed_raw=read(folder/'seed.json');seed=checked_srm(seed_raw)
        assert report['status']=='UNDETERMINED' and report['Fs'] is None
        model=read(folder/'input.json');identity=copy.deepcopy(model);identity.pop('nonlinear',None);identity.pop('load_steps',None)
        signature=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        raw=read(folder/'accepted.json') if report['accepted_steps'] else seed_raw;state=checked_srm(raw)
        assert raw['frames'][:len(seed.frames)]==seed_raw['frames']
        assert all(f.coupled.signature==signature for f in state.frames)
        path=read(folder/'path.json') if report['accepted_steps'] else []
        extra=state.frames[len(seed.frames):];assert len(extra)==len(path)==report['accepted_steps']
        cells=[SupportCell(s['vertices']) for s in model['regions'][0]['plastic_support']]
        works=[];maximum={};rescues=[]
        for i,(frame,row) in enumerate(zip(extra,path)):
            previous=state.frames[len(seed.frames)+i-1]
            assert frame.kind=='strength' and frame.coupled.factor==1. and frame.strength_factor>previous.strength_factor
            np.testing.assert_allclose(frame.strength_factor,row['F'],rtol=0,atol=1e-14)
            detail=row['detail'];assert detail['converged'] and detail['parent_preserved']
            if 'maximum_complementarity_residual' in detail:
                assert 0<=detail['maximum_complementarity_residual']<=1e-12 and 0<=detail['maximum_original_return_residual']<=1e-12
                method='complementarity'
            else:
                assert detail['physical_checks']['residual_history'][-1]<=1e-12;method='original'
            checks=detail['physical_checks']
            for key,limit in [('boundary_residual',1e-8),('constitutive_stress_residual',1e-8),('local_state_residual',1e-8),('relative_force_imbalance',1e-7)]:
                assert np.isfinite(checks[key]) and 0<=checks[key]<=limit
                maximum[key]=max(maximum.get(key,0.),checks[key])
            work=plastic_work_increment(cells,previous.coupled.plastic_states,frame.coupled.plastic_states)
            assert work>=-1e-12;works.append(work)
            if row.get('ordinary_failure'):
                assert method=='complementarity' and row['ordinary_failure']['parent_preserved']
                rescues.append(dict(F=row['F'],ordinary_code=row['ordinary_failure']['code']))
        if (folder/'attempts.json').exists():assert all(r['parent_preserved'] for r in read(folder/'attempts.json'))
        np.testing.assert_allclose(report['last_accepted_F'],state.current.strength_factor,rtol=0,atol=1e-14)
        rows.append(dict(name=name,accepted=len(extra),last_equilibrium_F=report['last_accepted_F'],Fs=None,
            nonnegative_increment_work=works,strict_physical=maximum,same_target_rescues=rescues,
            input_hash=digest(folder/'input.json'),history_hash=digest(folder/'accepted.json') if extra else digest(folder/'seed.json')))
    output='connected_regression.json' if case is None else f'connected_case{case}_regression.json'
    write(base/output,dict(status='PASS',rows=rows,Fs=None,release_authorized=False,
        scope='Connected strict equilibrium and history regression only. Local indicators, spatial convergence and independent limit certification remain separate.'))
    print('connected complementarity history regression PASS',names,flush=True)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--case',type=int,choices=[1,2,3,4]);args=parser.parse_args();main(args.case)
