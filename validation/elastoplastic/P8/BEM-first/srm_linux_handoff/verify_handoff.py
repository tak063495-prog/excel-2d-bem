"""Check a portable handoff before spending time on further nonlinear trials."""
import argparse
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent))
from relocate_case3 import read,digest
from runner import confined,validate_case,REPO
from verify_srm_exploration import checked_srm


def verify():
    manifest=read(HERE/'manifest.json');assert manifest['Fs'] is None and manifest['release_authorized'] is False
    for name,expected in manifest['checkpoint_hashes'].items():assert digest(confined(HERE,name))==expected,name
    for name,expected in manifest['code_hashes'].items():assert digest(confined(REPO,name))==expected,name
    for name,expected in manifest['protected_hashes'].items():assert digest(confined(REPO,name))==expected,name
    for name,job in manifest['jobs'].items():
        if 'checkpoint' not in job:continue
        folder=confined(HERE,job['checkpoint'])
        if job['kind']=='case_continuation':
            _,raw,rows,attempts=validate_case(folder);assert len(rows)+len(attempts)==job['completed_trials']
            assert len(rows)+len(attempts)+job['remaining_trials']==job['original_trial_budget']
            assert raw['frames'][-1]['strength_factor']==job['last_equilibrium_F']
        else:checked_srm(read(folder/'parent.json'))
    print('SRM handoff integrity PASS; this is not SRM/Fs or Linux release certification.',flush=True)
    return manifest


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.parse_args();verify()
