"""Recertification/rejection regression for the validation-only FEM history."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import time
import traceback
import numpy as np
from threadpoolctl import threadpool_limits

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'validation/elastoplastic/P8/reference'))
from slope_fem import SlopeFEM
from slope_history import frame, replay, restore, save, source_hashes


def run():
    manifest = json.loads((REPO / 'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    problem = SlopeFEM(dict(manifest['material'], c=20., phi_deg=5.), 2.)
    state = problem.initial()
    rows = []
    for load in [.1, .25, .5, .75, 1.]:
        state, report = problem.trial(.7, load, state)
        rows.append(frame(state, report))
    assert any(p.equivalent_plastic_strain > 0 for p in state.points)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'accepted.json'
        save(path, problem, 2., rows)
        restored, saved = restore(path, problem, 2.)
        assert restored.fingerprint() == state.fingerprint()
        assert np.array_equal(restored.u, state.u)
        first, _ = problem.trial(.8, 1., state)
        second, _ = problem.trial(.8, 1., restored)
        assert first.fingerprint() == second.fingerprint()
        corruptions = []
        def rejected(name, action):
            try:
                action()
            except ValueError:
                corruptions.append(name)
            else:
                raise AssertionError('Corrupt reference history accepted: ' + name)
        bad = copy.deepcopy(rows); bad[-1]['u'][problem.free[-1]] += .001
        rejected('non-equilibrium displacement', lambda: replay(problem, bad))
        bad = copy.deepcopy(rows); bad[-1]['u'][problem.fixed[0]] = .001
        rejected('prescribed displacement', lambda: replay(problem, bad))
        bad = copy.deepcopy(rows); bad[-1]['fingerprint'] = 'stale'
        rejected('plastic-history fingerprint', lambda: replay(problem, bad))
        bad = copy.deepcopy(rows); bad[1]['F'] = .8
        rejected('strength before full gravity', lambda: replay(problem, bad))
        bad = copy.deepcopy(rows); bad[1]['gravity'] = .1
        rejected('non-increasing gravity', lambda: replay(problem, bad))
        bad = copy.deepcopy(rows); bad[-1]['u'][problem.free[-1]] = float('nan')
        rejected('nonfinite displacement', lambda: replay(problem, bad))
        packet = json.loads(path.read_text(encoding='utf-8'))
        missing = copy.deepcopy(packet); del missing['frames'][-1]['fingerprint']
        path.write_text(json.dumps(missing), encoding='utf-8')
        rejected('missing history fingerprint', lambda: restore(path, problem, 2.))
        packet['source_hashes']['slope_fem'] = 'stale'
        path.write_text(json.dumps(packet), encoding='utf-8')
        rejected('changed numerical source', lambda: restore(path, problem, 2.))
    return dict(replayed_frames=len(rows), points=problem.m, rejected=corruptions,
                restart_fingerprint=first.fingerprint(),
                scope='Full virgin material replay and physical recertification; independent static discretization; shared MC law; not Fs')


def main():
    out = REPO / 'validation/elastoplastic/P8/regression/slope_checkpoint'
    out.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    with threadpool_limits(1):
        try:
            result = dict(status='PASS', detail=run())
        except Exception:
            result = dict(status='FAIL', traceback=traceback.format_exc())
    result.update(seconds=time.perf_counter()-start, source_hashes=source_hashes())
    (out / 'report.json').write_text(json.dumps(result, indent=2), encoding='utf-8', newline='\n')
    print(json.dumps(result), flush=True)
    return int(result['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
