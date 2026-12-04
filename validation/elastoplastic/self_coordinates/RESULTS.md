# Short self-coordinate followup: PASS

Numerical freeze: `80e0a6be9cc18eaf19969f7bd4855730bc14d24f`, based on
P7 main `842a0d65cec0494158dbf1521afa99a31e712c71`.
All 58 named regression groups passed, followed by a fresh static source review.
No unresolved finding remains in this repair's scope. P8 benchmark/SRM gates
remain incomplete and are not promoted by this followup.

## Reproduction and cause

Corner-graded P8 cylinder boundaries exposed a valid self-DE offset that was
larger than the existing natural-coordinate exclusion but became zero after
the source position was added to the mesh frame. Global mesh recentering alone
cannot resolve an element many orders smaller than that frame. The Kelvin
coincidence guard correctly raised rather than evaluating its singular kernel.
Valid odd Gauss order9 separately sampled the self collocation point during
provisional regular assembly, before the own block could be overwritten.

`Mesh.separation` computes the exact degree<=2 Taylor geometry difference
without adding an origin or subtracting nearly equal shape values. Own kernels
use it when mapped samples collide. Healthy samples keep their previous
arithmetic. Provisional regular own blocks use safe temporary samples and are
fully overwritten by direct self quadrature; a non-own collision still raises.
The original self-DE exclusion, singular guard, quadrature refinements and
physical residual gates are unchanged. No singular sample is silently dropped.

Gravity also retains known boundary field identities/natural parameters,
including reordered subsets, so curved self targets avoid a numerically
inaccurate closest-point inversion. This prevents a spurious polar near-rule
budget blowup. Default budgets remain unchanged; the explicit curved3D full
boundary test uses a 20-million-point budget and records its actual work.

## Final executed checks

| Evidence | Groups | Result |
|---|---:|---|
| Short straight/curved self integrals, odd Gauss, short curved gravity, 70-digit curved3D geometry, curved3D gravity/full+subset, healthy-matrix bitwise comparisons | 6 | PASS |
| Existing elastic/far3D/curved3D/23-edge baseline scripts | 4 scripts | PASS |
| Independent gravity references/columns/layers/I/O | 18 | PASS |
| P7 individual source actions and parameter sweeps | 22 | PASS |
| P7 2D uniform/mixed/gravity histories, restart/tangent/cache/fault guards | 7 | PASS |
| Nonassociated3D with independent volume-map reference | 1 | PASS |

Five failures are reproduced from actual pre-fix committed source. Independent
SciPy integration of the Kelvin line formula gives maximum self error
6.7728e-12 (gate1e-8), over lengths down to2^-28. Offset by(1e6,-2e6), repaired
matrices agree bitwise. All-near dense/FMM actions agree within1e-12. A separate
70-digit Decimal geometry reference checks144 curved3D samples: maximum
relative error1.9943e-16, including96 cases where rounded world differences
were zero. Healthy 2D/3D constant/quadratic boxes and a curved3D sphere have
G/H matrices bitwise equal to the actual pre-fix committed implementation.

The full curved3D boundary gravity displacement agrees with direct integration
to1.5e-15 relative; gradients are finite and reordered subset outputs agree
within1e-12. Final coupled solutions keep the original boundary/constitutive/
local1e-8 and force1e-7 gates, and rejected histories remain immutable.

## Review, candidate failures and limits

The review after all final regressions rechecked exact Taylor coefficients,
source/target signs and units, dummy-block overwrite, non-own error handling,
known-node ownership, preserved log/area/local terms, fixed thresholds and
source provenance. `final_static_review.json` records the review and committed
LF hashes for all29 package modules.

The first candidate used element-local coordinates unconditionally. Although
mathematically equivalent, changed healthy rounding exposed an inexact-solve
line-search failure in one mixed plane-stress case. The final repair switches
only on an actual mapped collision and verifies healthy matrices bitwise.
The initial curved3D FMM boundary test also exceeded its point budget before
known boundary parameters were retained. These failures and early superseded
regressions are retained under `candidates/always_local`; they are not substituted
for final frozen-file runs. Their source versions may be mixed because edits
were still in progress. Only final named reports decide this followup.

This fixes mapped self coincidence and odd-order provisional self evaluation.
It does not guarantee arbitrary high-aspect discretization accuracy or improve
all near interactions. Accuracy still requires integration/spatial checks.
The followup does not change material returns or nonlinear acceptance. P8's
coarse cylinder force imbalance remains a separate discretization issue;
further boundary refinement is required instead of relaxing its1e-7 gate.
VBA/XLSM/ZIP are unchanged.

Reproduce using the configured Python environment from the repository root:

```text
python source/elastic_bem_unified/verify_self_coordinates.py
python validation/elastoplastic/self_coordinates/run_regression.py baseline
python validation/elastoplastic/self_coordinates/run_regression.py source
python validation/elastoplastic/self_coordinates/run_regression.py coupling2d
python validation/elastoplastic/self_coordinates/run_regression.py coupling3d
python validation/elastoplastic/self_coordinates/finalize_review.py
```

Each group redirects results to this followup rather than overwriting P7's
committed reports. Windows11/Python3.13.14/NumPy2.5.4/SciPy1.18.1, BLAS1.
