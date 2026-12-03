# P2 — PASS (2026-12-04)

Numerical implementation/run: `29b67fe`; final input-guard correction and
targeted regression: `2fa4c00`. Baseline main: `c51d023` (P1).
Original run reports and hashes are retained without rewriting their provenance.

Reproduce from repository root:

```powershell
.venv\Scripts\python.exe source/elastic_bem_unified/verify_plastic_integrals.py
.venv\Scripts\python.exe source/elastic_bem_unified/verify_plastic_input_guards.py
```

- 40 source-integral cases passed: triangle, quadrilateral, tetrahedron and
  convex 8-vertex box, degree 0/1/2, inside/outside targets, both 2D plane
  states and 3D; free-eigenstrain/full-restraint patches; continuous subdivision;
  1e6 translations and binomial basis shifts; continuous/discontinuous face
  traction limits; continuous displacement at exact faces/corners; invalid
  support geometry, overlap and exhausted-budget rejection.
- Independent volume-oracle displacement relative error <= 2.525e-13 and
  stress relative error <= 7.621e-10 in the operator cases, below the required
  1e-8 and 1e-6 gates. Reference angular refinement was itself checked. Exact-
  face/corner displacement differences are <= 1.802e-11 relative.
- 3D free expansion: maximum stress error 1.594e-11 kPa. Full restraint:
  5.876e-9 kPa. Continuous subdivision: stress difference 2.332e-14 kPa.
  Across cell faces, halving the finite side offset halves the traction
  difference for continuous and discontinuous P. These are side-limit
  convergence tests, not equality at finite offset or a unique face stress.
- Recorded process peak working set: 168,480,768 bytes, including the volume
  oracle. Each case records time. These observations are not a speed claim.
- Fresh `verify.py` passed (`elastic_regression/`). Every pre-existing P1
  numerical module hash is unchanged, so the complete prior P1 gravity/elastic
  regression evidence remains applicable. No repeated FMM speed claim is made.

Initial attempts remain FAIL in `initial/`: coarse reference angular orders
did not satisfy the reference-convergence gate; some strict production DE
refinements exhausted the first point budget. Reference orders and permitted
point counts were increased, with bounded kernel chunks. No accuracy tolerance
was weakened and no failed reference was treated as a certified result.

## Static review and follow-up regression

After all 40 cases and fresh elastic verification, re-read both complete new
modules: closed geometry/orientation, polynomial mixed terms and translation,
divergence decomposition, 2D logarithmic correction, target-gradient signs,
local -P, plane-stress condensation, self quadrature at faces/corners, memory
chunks, overlap constraints and failure handling. The numerical run's twelve
source hashes matched its files at that review.

The review found two input-validation gaps: an empty shaped vertex array was
indexed before rejecting its size, and a NaN/nonintegral point budget could
bypass budget validation. Commit `2fa4c00` fixes only those guards; mathematical
integrands are unchanged. Fifteen targeted checks passed, including a valid
3D hydrostatic self-source compared with the cubic-symmetry/trace solution.
The guard diff and final twelve module hashes were then reviewed again; no
unresolved defect was found in the changed scope. Both the original numerical
report and final guard report preserve their own tested commit/hashes.

The implementation is a source API, not a completed plastic solver. Host-
material containment will be enforced by the later coupled model. Convex-hull
8-vertex supports are not general curved/mapped hexahedra. Exact face stresses
require a side. P3–P19 remain pending; VBA/XLSM/distribution ZIP are unchanged.
