# P7 source FMM and reduced coupling

Status: P7 PASS. Numerical implementation `f693036` passed 53 named regression
groups. The post-regression review repaired two report descriptions in
`5721915`; whole-module arithmetic AST equality and bitwise numerical/API
replays verify that those repairs change reporting only. Final results and
limits are in `validation/elastoplastic/P7/RESULTS.md`.

## Operators and coordinates

`source_tree.py` builds separate arbitrary-target and source trees. A source
owns its entire cell or boundary-panel Bernstein envelope. Dyadic partitions
use tight leaf envelopes and bottom-up conservative nested boxes; the dual
walk assigns each Cartesian target/source pair once to near or far. Expansion
boxes contain the full source geometry, not only its centroid. Kernel
translations use a target-node coordinate frame and exact geometric cache
keys. No rounded translation offsets are used.

`source_fmm.py` performs P2M, M2M, M2L, L2L and L2P with tensor Chebyshev
interpolation. Callers provide moments and add the disjoint direct near action.
Displacement and target-gradient Kelvin kernels have separate output
components. Cache identities include material, dimension, polynomial degree,
source/target kinds, actual source geometry, envelopes and accuracy settings.
Near and hierarchy operations, cache usage and direct fallbacks are reported.

Known gravity uses moments for `(y.n)` and `-n_j`, combined with target factors
`1,x_j`. The displacement flux has factor 1/2; its target gradient has factor
1. The 2D logarithmic term `a*area*b/2` is added once globally. Curved geometry
moment quadrature accounts for its polynomial mapping and triangle Duffy
Jacobian. Direct near integration requires two refinements; zero flat-face
flux is skipped before a singular kernel is evaluated.

`plastic_fmm.py` accepts degree 0/1/2 eigenstress polynomials. Writing
`div P(y)=q+D*y` in the common small frame gives displacement volume weights
`q/2+D*y/3+D*x/6`, and gradient weights `q+D*y/2+D*x/2`.
Multiplication by `y.n-x.n` separates constant, linear and quadratic target
factors. The 2D log correction uses each polygon's true area centroid, not
its vertex average. Near evaluation uses the existing P2 integrals, subtracts
its already-included log correction, then adds the global correction once.
Stress is `C:sym(gradient)-P_inside`; ambiguous support-face stress is rejected.
Continuous face displacement is supported separately. Plane-stress source
condensation follows P2, including its out-of-plane eigenstress coefficient.

Initial coarse settings failed the 1e-5 action target, particularly for isolated
far targets with degree-two sources. The final source regression checks both
the full field and the far-target field, sweeps p/leaf/theta, and uses p8 in 2D,
p6 in 3D and theta=.08 for the polynomial fixtures. Those measured settings are
not a uniform error bound for arbitrary input. A quadrature-converged report
does not certify the FMM approximation; individual operators explicitly report
that independent comparison is required.

## Fixed linear actions and nonlinear acceptance

`constant_source_action.py` freezes all constant-source tensor-basis quadrature
during setup. It stores only the reported direct near blocks in CSR and local
moment templates; every matvec uses the same coefficients. A GMRES Jv does not
change quadrature, truncate small plastic strains or invoke the constitutive
law inside the FMM. The near density can reach 1 in small/elongated cases:
these are explicitly reported full direct fallbacks, with their storage and
time included. The hierarchy has a bounded translation cache, source templates
and temporary near-assembly allocations are budgeted, and quadrature point
limits are enforced.

`fmm_elastoplastic.py` connects these Q/R actions, gravity and the existing
boundary FMM to P5's reduced nonsymmetric Newton/GMRES method. Select explicitly:

```json
{
  "solver": {"backend": "fmm", "p": 8, "theta": 0.18, "leaf": 4},
  "nonlinear": {"method": "reduced_fmm"},
  "plastic_fmm": {"theta": 0.18, "leaf": 1}
}
```

Use p6 for the 3D boundary operator. The full MC support partition and other
P4 inputs are still required. The default elastic/dense/reduced methods keep
their existing dispatch and arithmetic. Automatic FMM selection is disabled;
adaptive replay with FMM is explicitly unsupported in this phase.

The fixed boundary bundle can be reused after a support-only change. L/Q/R
and their trees are rebuilt. Changed boundary geometry, material, BC or
accuracy invalidates the bundle. Accepted-state restart signatures/checksums
are unchanged. Failed actions and independent final checks leave the accepted
history intact and classify the load step as UNDETERMINED, never collapse.

Every accepted FMM step is checked using direct boundary blocks and fresh
P2 source integrals. Physical gates remain 1e-8 for boundary/constitutive/local
residuals and 1e-7 for force imbalance. Applying the approximate FMM twice is
not used as its accuracy certificate. The existing boundary discretization
and constitutive collocation errors still require spatial convergence.

## Explicit costs and limits

The boundary-to-interior strain map L remains an explicitly assembled dense
map, and the existing P5 local derivative block also uses dense storage.
Neither a global dense A, dense Q/R nor a dense Schur matrix is assembled by
this backend. The existing conservative P4 total-unknown/memory limits remain;
this phase does not establish unrestricted large-model scaling. Boundary FMM
near matrices and source near CSR can become full for all-near geometry.

Full cold solve measurements include assembly, preconditioning/inner and outer
iterations, direct final certification and archive I/O. The performance runner
uses separate processes for each backend/repetition, BLAS threads=1, four
mesh/support levels and 1/5/20/100 percent yielded volume. It checks the actual
yielded fraction and compares accepted boundary/stress/plastic histories for
every repetition. One complete warmup and three measured runs are used.
Small cases measured so far favor dense; no speed advantage or auto calibration
is claimed. Independent FEM speed comparisons are not provided by this phase.

## Reproduction

From the repository root in the configured Python environment:

```text
.venv/Scripts/python.exe source/elastic_bem_unified/verify_source_fmm.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_fmm_coupling.py
.venv/Scripts/python.exe source/elastic_bem_unified/verify_fmm_coupling.py --3d
.venv/Scripts/python.exe source/elastic_bem_unified/verify_fmm_elastoplastic.py
.venv/Scripts/python.exe validation/elastoplastic/P7/run_compat.py
```

`--smoke` on the performance runner executes only two small fixtures with one
measured repetition and is not the required performance gate. Intermediate
probes/candidates and superseded partial runs are kept separately from final
reports. Their successful subcases do not imply completion of the phase.
