# P5: fixed elastic block elimination

`BoundaryActions` in `elasticbem.model` exposes the existing bonded multi-region
unknown map: `decode`, `apply`, `matvec`, `pre`, `operator` and `preconditioner`.
`from_model` builds an isolated fixed elastic model. Coupled problems pass their
already built elastic regions directly. The old `solve_model` result and
default elastic behavior are preserved. Boundary residual sign remains H u-G t.
The small local preconditioner pseudoinverses are unchanged; a global explicit
inverse is never constructed.

Unknown vectors must be finite real arrays with the fixed unknown count (a
single-column vector is also accepted). `apply` expects one NumPy displacement
and traction array per fixed region. Extra unknowns, missing region fields and
nonfinite data are rejected instead of being silently truncated.

MC input can select `nonlinear.method`:

- `monolithic` (default): P4 full boundary/plastic Newton reference.
- `reduced_lu`: one LU factorization of fixed A, reused across all increments.
- `reduced_matrix_free`: global A is a LinearOperator, with GMRES inverse actions
  and a GMRES semismooth Newton Jv solve; no global A or reduced Jacobian array.

For p=P/E, the LU path computes z_b=A^{-1}b, Z_p=A^{-1}Q and
S=L Z_p+R through solves, then z=f z_b+Z_p p and epsilon=f epsilon_elastic+S p.
The matrix-free path applies the same expressions through inverse actions.
Its Jv is v-B[L A^{-1}(Qv)+Rv], where B is the exact local MC update derivative.
R and the local plastic stress term remain present. Nonassociated tangents are
nonsymmetric; CG is not used.

Inexact elastic GMRES tolerances tighten with the current outer residual and
are recomputed at 1e-13 before acceptance. Each inverse and Jv solve checks its
true unpreconditioned residual. Algebraic convergence is followed by P4's fresh
boundary, constitutive and reaction checks at unchanged physical tolerances.
Failure to solve an inner system is an explicit failed trial and does not commit
history or imply collapse. Restart and late-quadrature rollback use the same
versioned accepted states as P4, including cross-method restart.

Jv itself always uses 1e-13 elastic inverse actions. Reusing the looser outer
residual tolerance inside this Krylov action can make it inconsistent with the
1e-9 tangent solve tolerance; a gravity-column regression exposed that failure.
Only residual evaluation uses adaptive inverse accuracy.

`ReducedElastoplasticProblem(model, fixed_sources=previous_problem)` can reuse
copies of fixed Q/R maps. A full fixed-model signature must match, except load
steps and nonlinear controls; incompatible caches are rejected. It retains no
reference global A. This enables the 3D full/reduced comparison to reuse the
already certified source integration while rebuilding A/action and L. Both
methods also exercise fresh source assembly in 2D tests.

Matrix-free here refers to the global boundary block and reduced Jacobian.
This phase still uses dense per-region boundary operators and explicit L/Q/R
maps. Plastic FMM is P7; no full memory or time scaling advantage is inferred.
The conservative P4 dense memory/unknown guards remain in force.

Plastic/gravity potentials use only Kelvin displacement and its gradient.
`kernels` and `gradients` now accept keyword-only `traction=False` to omit the
unused traction kernel/gradient, returning None for that component. Defaults
preserve the old outputs. Displacement and gradient arrays are checked bitwise
against committed pre-P5 functions, and P1/P2 independent regressions are rerun.
Quadrature refinement, point budgets and all physical tolerances are unchanged.

Validation includes same-increment/history full vs reduced solutions, mixed
elastic/MC interfaces, multiple cells, directional tangents, immutable rejected
history, saved restart, source-cache mismatch and actual old-code boundary
actions. The latter extracts the pre-P5 nested functions from committed main
and checks decode/action/preconditioner bitwise on random vectors in all 12
original dimension/state/order/model combinations.

Results and limitations are recorded under `validation/elastoplastic/P5/`.
