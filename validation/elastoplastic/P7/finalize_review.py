"""Assemble the completed post-regression review and phase evidence index."""
import hashlib,json,subprocess
from datetime import datetime,timezone
from pathlib import Path
from collect_results import run as numerical
from static_equivalence import run as compatibility
from metadata_review import run as metadata

HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]


def write(name,value):
    (HERE/name).write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf-8',newline='\n')


def main():
    data=numerical();default=compatibility();repaired=metadata()
    assert all(r['status']=='PASS' for r in (data,default,repaired))
    source_commit=subprocess.check_output(['git','rev-parse','5721915'],cwd=REPO,text=True).strip()
    content={}
    for name,digest in repaired['source_sha256_lf'].items():
        raw=(REPO/name).read_bytes();blob=subprocess.check_output(['git','show',f'{source_commit}:{name}'],cwd=REPO)
        canonical=raw.replace(b'\r\n',b'\n');assert hashlib.sha256(canonical).hexdigest()==digest
        assert canonical==blob.replace(b'\r\n',b'\n'),name
        content[name]=dict(working_raw_sha256=hashlib.sha256(raw).hexdigest(),canonical_lf_sha256=digest,
                           committed_lf_sha256=hashlib.sha256(blob.replace(b'\r\n',b'\n')).hexdigest())
    topics=[
        'H u-G t signs, shared-interface scaling, normalized Q/R/L and reduced residual',
        'gravity Euler factors 1/2 displacement and 1 gradient; exact once-only 2D area/log term',
        'degree0/1/2 separated target factors, source divergence derivatives and true area centroid',
        'stress local -P and plane-stress effective source; ambiguous face stress rejected',
        'conservative full Bernstein/cell envelopes, nested transfer boxes and exclusive pair coverage',
        'small coordinate frames, exact translation keys and geometry/material/degree/target/accuracy identities',
        'fixed basis quadrature in Krylov actions; nonsymmetric GMRES and fixed 1e-13 Jv inverse',
        'independent direct boundary/P2 final certification; original physical gates unchanged',
        'immutable accepted history, restart, rejected/stale trial and late-failure rollback',
        'support-only boundary reuse and changed material/BC/accuracy invalidation',
        'finite real inputs/actions, source quadrature points, bounded translation/workspace and near-assembly budgets',
        'explicit dense L/local derivative and possibly full near CSR; no hidden dense source or Schur assembly',
        'full isolated cold timing/RSS, actual yielded fractions, actual far coupling and no auto/speed claim',
        'default 23-module preservation and only explicit reduced_fmm dispatch'
    ]
    review=dict(status='PASS',reviewed_at=datetime.now(timezone.utc).isoformat(),
                review_order='all final numerical regressions completed, then static review, reporting repairs, bitwise/API replay, and static re-review',
                numerical_commit=data['numerical_implementation_commit'],final_source_commit=source_commit,
                reviewed_topics=[dict(topic=t,status='PASS') for t in topics],
                findings=[dict(id='P7-R1',kind='reporting',problem='complete gravity action inherited far-only engine scope',resolution='label complete far/near/log action',status='FIXED'),
                          dict(id='P7-R2',kind='reporting',problem='global source matrix flag did not accurately describe full all-near CSR fallback',resolution='label absence of dense allocation and explicitly describe possibly full near CSR',status='FIXED')],
                unresolved_findings=[],metadata_repairs=repaired,default_arithmetic_proof=default,
                committed_source_hashes=content,heavy_regression_repetition='not repeated after report-only repairs: whole-module arithmetic AST equality and actual displacement/gradient/history bitwise replays PASS')
    write('numerical_gate.json',data);write('default_arithmetic_equivalence.json',default);write('metadata_review.json',repaired)
    write('final_static_review.json',review)
    result=dict(phase='P7',status='PASS',numerical=data,post_regression_static_review='final_static_review.json',
                final_source_commit=source_commit,scope='opt-in fixed-support source FMM and P5 reduction; P8/P9 not claimed',
                limitations=['explicit dense L/local derivative and conservative existing P4 unknown/memory limits',
                             'near CSR can be full; 3D one-cell coupled fixture is a direct-near degeneration, with separate real far 3D source regressions',
                             'adaptive FMM replay unsupported; exact boundary bundle reuse is tested for support-only changes',
                             'measured small models favor dense; no auto switch or speedup claim',
                             'Windows evidence only for this extension; Linux release reproduction belongs to P9'])
    write('report.json',result)
    table='\n'.join(f"| {r['level']} | {100*r['plastic_fraction']:g}% | {r['dense_median_seconds']:.3f} | {r['fmm_median_seconds']:.3f} | {r['dense_over_fmm_ratio']:.3f} |" for r in data['performance'])
    results=f'''# P7 regression and post-regression static review: PASS

Numerical implementation: `{data['numerical_implementation_commit']}`.
Final source with reporting repairs: `{source_commit}`.
All 53 named required groups passed. The final review occurred after those
regressions, repaired two reporting descriptions, then rechecked the code.
Whole-module arithmetic AST equality and actual displacement/gradient/accepted
history bitwise replay passed; no unresolved P7 finding remains.

| Final evidence | Named groups | Result |
|---|---:|---|
| Individual source actions, 2D/3D, polynomial0/1/2, curved geometry, shifts, partition, guards and sweeps | 22 | PASS |
| 2D uniform/mixed/gravity coupling, restart/tangent, cache and injected failures | 7 | PASS |
| 3D nonassociated phi25/psi10, independent volume-map reference | 1 | PASS |
| Four mesh/support levels x 1/5/20/100% actual yielded volume, warmup+3 repetitions | 16 | PASS |
| Existing elastic/far3D/curved3D/23edges, P5 quick8, P6 history12, MC28 | 7 scripts/groups | PASS |

Final physical maxima across {data['accepted_physical_check_records']} recorded
accepted checks: boundary {data['maximum_physical_residuals']['boundary_residual']:.6g},
constitutive {data['maximum_physical_residuals']['constitutive_stress_residual']:.6g},
local {data['maximum_physical_residuals']['local_state_residual']:.6g}, force
imbalance {data['maximum_physical_residuals']['relative_force_imbalance']:.6g}.
Original gates remain 1e-8 / 1e-7. Full/reduced histories meet 1e-6.
The independent 3D volume reference gave maximum boundary/stress/plastic-strain
differences 1.2113e-11 / 2.3776e-11 / 1.2456e-11 and tangent error 6.9289e-12.
Individual actions meet the initial 1e-5 gate, including isolated far targets.
Nineteen NPZ archives preserve actual/reference arrays and absolute errors.

## Complete measured solves

Seconds are medians of three isolated child processes after one complete warmup
per backend/condition. Wall time includes interpreter/imports, setup, all load
steps, preconditioning/inner and outer iterations, direct final boundary/source
certification, and archive/result I/O. Setup, solve+certification and archive
times are also saved separately. No source/operator cache is shared between
backends or repetitions. BLAS threads=1. Each yielded fraction is measured from
accepted plastic histories and cell volumes, not inferred from a material flag.

| Mesh/support level | Yielded volume | Dense s | FMM s | Dense/FMM |
|---|---:|---:|---:|---:|
{table}

All measured conditions favor dense. No auto switch or speed advantage is
claimed. Maximum isolated process peak RSS was dense
{data['maximum_isolated_process_peak_RSS_MB']['dense']:.3f} MB and FMM
{data['maximum_isolated_process_peak_RSS_MB']['fmm']:.3f} MB, including imports.
The largest all-plastic coupled fixture has 96 boundary DOF and 16 state points;
its displacement/strain source plans have 64/4 real far Cartesian pairs. The
3D one-cell nonlinear fixture is all-near, with real far 3D displacement/stress
tested separately. No large-model or 3D nonlinear speedup is established.

Environment: Windows 11, AMD Ryzen 7 7840U (8 cores/16 threads), 51,337,199,616
bytes RAM; Python 3.13.14, NumPy 2.5.4, SciPy 1.18.1, BLAS threads=1.

## Review findings, failures and provenance

R1 corrected a gravity report that inherited the engine's far-only scope even
though it included direct near/log terms. R2 replaced an overbroad global
source-matrix flag with an explicit dense-allocation flag and full-near CSR
description. `metadata_review.py/json` verifies the repaired two entire modules
have identical arithmetic AST and replays gravity arrays and a public coupled
history bitwise. `static_equivalence.py` and `default_arithmetic_equivalence.json` prove all default
arithmetic of the 23 preexisting modules is preserved (inline the unchanged
backend check and remove only the new opt-in dispatch); 29 modules compile.
Canonical LF hashes match committed sources; raw Windows line endings are
recorded separately. Frozen regression hashes match numerical commit f693036.

`probes/` retains failed/coarse calibration, an initial test-harness inheritance
error, superseded candidate source/coupled runs, and a partial nonisolated
performance run. These are not final phase results. Coarse p/theta settings
failed 1e-5, including isolated 3D linear/quadratic far fields; tighter separation
fixed the measured error. No numerical acceptance threshold was relaxed.
The collector normalizes Windows path separators before comparing module
hashes; its initial path-spelling mismatch was a reporting harness error.

Limits: fixed supports for this opt-in backend; L and the local derivative
remain explicit dense maps; direct near CSR may be full; existing conservative
unknown/memory checks remain. Material MC is local/exact, not FMM approximated.
Every accepted FMM solve is independently certified directly. Spatial yielding,
localization and benchmark/Fs convergence belong to the following gates.
Adaptive FMM replay, P8 benchmarks/SRM and P9 Linux/release are not claimed.

Reproduction commands are in `docs/elastoplastic_bem/P7_FMM.md` and all final
test runners are committed. `collect_results.py` validates the named numerical
reports/archives. `finalize_review.py` assembles this index after the completed
post-regression review and executable compatibility/report-repair checks.
'''
    (HERE/'RESULTS.md').write_text(results,encoding='utf-8',newline='\n')
    print(json.dumps(dict(status='PASS',numerical_groups=data['total_named_groups'],unresolved_review_findings=0,final_source_commit=source_commit)))


if __name__=='__main__':main()
