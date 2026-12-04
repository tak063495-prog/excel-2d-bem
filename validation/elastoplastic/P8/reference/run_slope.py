"""Independent fixed-case static SRM comparison; accepted roots are not Fs.

Run from any directory with the repository virtualenv. BLAS is fixed to one.
Every accepted frame is saved before starting the next nonlinear solve.
"""
import argparse
import json
from pathlib import Path
import sys
import time
import traceback

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / 'source/elastic_bem_unified'))
from threadpoolctl import threadpool_limits
from slope_fem import SlopeFEM, TurningCandidate
from slope_history import frame, restore, save, source_hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['Case1', 'Case2', 'Case3', 'Case4'])
    parser.add_argument('--h', type=float, default=2.)
    parser.add_argument('--initial-strength', type=float)
    parser.add_argument('--loads', type=float, nargs='*')
    parser.add_argument('--strengths', type=float, nargs='*', default=[])
    parser.add_argument('--displacements', type=float, nargs='*', default=[])
    parser.add_argument('--control-point', type=float, nargs=2, default=[4.61182336182336, 10.])
    parser.add_argument('--resume', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    manifest = json.loads((REPO / 'docs/elastoplastic_bem/srm_cases_1_4.json').read_text(encoding='utf-8'))
    cases = manifest['cases']
    case = next(c for c in cases if c['id'] == args.case)
    material = dict(manifest['material'], c=case['c'], phi_deg=case['phi_deg'])
    initial = args.initial_strength if args.initial_strength is not None else {'Case1': .4, 'Case2': .7, 'Case3': .7, 'Case4': 1.}[args.case]
    loads = args.loads if args.loads is not None else ([] if args.resume else [.1, .25, .5, .75, 1.])
    args.out.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    rows = []
    frozen_hashes = source_hashes()
    with threadpool_limits(1):
        try:
            problem = SlopeFEM(material, args.h)
            state = problem.initial()
            if args.resume:
                state, rows = restore(args.resume, problem, args.h)
                if state.frames:
                    initial = state.frames[-1][0]
            control = problem.control_row(args.control_point)
            def accepted(candidate, report):
                if source_hashes() != frozen_hashes:
                    raise RuntimeError('Reference source changed during numerical run.')
                rows.append(frame(candidate, report))
                save(args.out / 'accepted.json', problem, args.h, rows)
                print(json.dumps(report), flush=True)
            for load in loads:
                if state.frames and (load <= state.frames[-1][1] or state.frames[-1][1] == 1.):
                    raise ValueError('Gravity must increase before strength reduction.')
                state, report = problem.trial(initial, load, state)
                accepted(state, report)
            for F in args.strengths:
                if not state.frames or state.frames[-1][1] != 1. or F <= state.frames[-1][0]:
                    raise ValueError('Strength must increase after full gravity.')
                state, report = problem.trial(F, 1., state)
                accepted(state, report)
            for target in args.displacements:
                state, report = problem.displacement_trial(state, control, target)
                accepted(state, report)
            result = dict(status='COMPLETED_EQUILIBRIA_ONLY', Fs=None)
        except TurningCandidate as exc:
            result = dict(status='CERTIFIED_TURNING_CANDIDATE', candidate=exc.report, Fs=None,
                          classification='Uncommitted; mechanism and Fs convergence unestablished')
        except Exception:
            result = dict(status='UNDETERMINED', traceback=traceback.format_exc(), Fs=None)
    result.update(seconds=time.perf_counter() - start, accepted_frames=len(rows),
                  source_hashes=frozen_hashes, case=args.case, grid_h=args.h,
                  scope='Independent P2 triangular global assembly; shared exact MC point law; not Fs certification')
    (args.out / 'report.json').write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf-8', newline='\n')
    print(json.dumps(result), flush=True)
    return int(result['status'] == 'UNDETERMINED')


if __name__ == '__main__':
    raise SystemExit(main())
