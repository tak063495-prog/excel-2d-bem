# P1: constant gravity in a finite closed region

Unit weight `regions[].material.gamma` is in kN/m³ and defaults to zero.
`gravity_direction` is a finite nonzero model-level vector, normalized once;
the default is down along the last coordinate. Do not multiply gamma by
9.81 again. Region-wise gamma permits different densities at bonded interfaces.
The only implemented material model at this stage is `elastic`; an explicit
`mohr_coulomb` request is rejected instead of silently giving an elastic result.

## Derivation and implementation audit

With source minus target `r`, target derivative `dU`, and outward source normal:

- In 3D `div_source(r U) = 2 U`, hence `f_g = integral_boundary((r.n) U b)/2`.
- In 2D `U = A log(|r|/r0) + B(r/|r|)` and `A = -a I`, where
  `a=(3-4 nu_eff)/(8 pi mu (1-nu_eff))`. Since `div(r U)=2 U+A`,
  the surface integrand is `(r.n) (U b/2 + a b/4)`. The second term is
  essential; omitting it changes the body-load vector in the 2D benchmark.
- The target derivative has degree `1-d` in either dimension. Its volume
  integral is therefore `integral_boundary((r.n) dU b)`, with coefficient
  **one**, not one-half. The interior stress contribution is C times its
  symmetric part. The adaptive interior rule tests this contribution together
  with the existing boundary-field contribution.
- The residual audited in P0 is `H u - G t`; the body displacement source is
  added with a positive sign to its RHS. The boundary operator and interface
  unknown construction are unchanged. FMM can still apply the elastic boundary
  operator; the new known source is integrated directly until P7 acceleration.

Both source and target use the same recentered geometry. Public mesh, report,
CSV, VTK and NPZ positions remain absolute. NPZ retains the input model, and
`evaluate_fields.py` restores gamma and direction when reconstructing material.

`boundary_rhs` requires two successive refinements, and raises on unmet
accuracy. Capped self orders are never repeated to manufacture convergence.
Exactly coplanar faces have an identically zero `r.n` contribution and may be
skipped before evaluating their singular kernel. A non-coplanar curved face
uses the self rule and is subject to the same convergence requirement.

## Validation definition

The oracle numerically integrates an independently implemented Kelvin U over
signed Duffy box pyramids. It does not call the production kernel, use the
surface homogeneity identity, or insert the logarithmic area correction.
Increasing face/radial orders checks the reference itself. Target finite
differences of those independent volume integrals check the production gradient.
Targets include inside, outside, exact corner and near-face positions.

The constrained-column analytic solution, height H and downward axis z, is
`sigma_zz = -gamma (H-z)` and
`u_z = gamma (z²/2-H z)/(lambda+2 mu)` with zero lateral strains.
For two layers the stress includes the weight above and displacement is
integrated separately with each layer's constrained modulus, maintaining
continuity. All component stresses, center and 10-micrometre near-face points,
boundary displacements and global reaction balance are checked for quadratic
elements. The existing tolerances are retained.

Constant-element spatial convergence is assessed at the fixed interior point.
The first attempt also sampled 10 micrometres from the boundary on very coarse
constant meshes: those stress errors were not monotone, and one 3D point could
not complete the existing two-refinement check within the default point budget.
That unsuccessful run is retained as FAIL in `P1/initial/`. It is not converted
into a successful near-boundary estimate or covered by the interior-convergence
claim. Near-face accuracy in the required manufactured test uses quadratic
fields, capable of representing the quadratic displacement exactly. Arbitrary
coarse constant meshes still need their own accuracy/convergence assessment.

Phase status and the static review performed **after** the final regression
are recorded in `validation/elastoplastic/P1/RESULTS.md` when complete.
The source here is Python only; VBA and distributed Excel files are unchanged.
