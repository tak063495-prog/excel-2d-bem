# P7 regression and post-regression static review: PASS

Numerical implementation: `f693036568b4139d9c438aa383f2ab052e9fb177`.
Final source with reporting repairs: `5721915c139ad86f673614bcdcb6a52a7e289e29`.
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

Final physical maxima across 574 recorded
accepted checks: boundary 1.31616e-10,
constitutive 4.04284e-11,
local 4.02431e-15, force
imbalance 8.33129e-09.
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
| 1 | 1% | 1.491 | 2.678 | 0.557 |
| 1 | 5% | 1.501 | 2.879 | 0.521 |
| 1 | 20% | 1.415 | 2.421 | 0.584 |
| 1 | 100% | 1.420 | 1.599 | 0.888 |
| 2 | 1% | 2.874 | 8.966 | 0.320 |
| 2 | 5% | 2.797 | 8.234 | 0.340 |
| 2 | 20% | 2.514 | 7.199 | 0.349 |
| 2 | 100% | 2.712 | 5.151 | 0.527 |
| 3 | 1% | 6.507 | 19.438 | 0.335 |
| 3 | 5% | 5.416 | 15.849 | 0.342 |
| 3 | 20% | 4.652 | 13.640 | 0.341 |
| 3 | 100% | 4.839 | 8.952 | 0.541 |
| 4 | 1% | 10.535 | 25.890 | 0.407 |
| 4 | 5% | 9.857 | 23.337 | 0.422 |
| 4 | 20% | 8.644 | 22.130 | 0.391 |
| 4 | 100% | 10.283 | 19.258 | 0.534 |

All measured conditions favor dense. No auto switch or speed advantage is
claimed. Maximum isolated process peak RSS was dense
78.918 MB and FMM
94.520 MB, including imports.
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
