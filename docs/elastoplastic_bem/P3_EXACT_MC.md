# P3: exact Mohr–Coulomb material points

The new API is `elasticbem.constitutive_mc.integrate(total_strain, parameters,
accepted_state, state=...)`. It is a local constitutive update, not yet a global
plastic BEM solve. The old model JSON still rejects an unimplemented MC solve.

## Model and conventions

Small symmetric tensor strains, tensile-positive stresses, kPa, degrees.
Parameters: E>0, -1<nu<0.5, c>=0, 0<=psi<=phi<90 degrees. The optional tensile
cutoff is deliberately rejected until separately implemented/verified; it is
not silently applied. Negative dilation or dilation above friction is outside
this initial validated parameter contract.

For each ordered pair i!=j in principal coordinates:

```text
f_ij = (1+sin(phi)) sigma_i + (-1+sin(phi)) sigma_j - 2 c cos(phi) <= 0
g_ij = (1+sin(psi)) sigma_i + (-1+sin(psi)) sigma_j
sigma_new = sigma_trial - C G_active^T delta_lambda
delta_lambda >= 0, f <= 0, delta_lambda*f = 0.
```

The six surfaces retain the exact nonsmooth hexagonal geometry. In 3D the
production code tries the face and the two ordered ridges, then a certified
apex cone representation. No rounded Drucker–Prager replacement is used.
At phi=c=0 the yield set is the hydrostatic line; the special exact return
preserves mean stress and makes all deviatoric strain plastic.

For c=0 in plane stress the admissible stress set is exactly sigma=0, because
sigma_zz=0 and the maximum/minimum-principal MC inequality cannot admit any
nonzero principal stress. With psi=0 the thickness strain uniquely preserves
trace(epsilon_p), and the in-plane tangent is **zero even at zero strain**.
With psi>0 thickness/plastic history is nonunique, including at the origin;
the code refuses that update before any elastic predictor is accepted.

Plane strain embeds epsilon_zz=0 and retains the full 3D plastic strain and
sigma_zz. Plane stress simultaneously solves active-surface multipliers and
unknown thickness strain with sigma_zz=0, using fixed in-plane principal axes.
It checks all candidate stress/thickness histories for uniqueness. Its tangent
is condensed from the full constitutive tangent, not from the elastic nu alone.

## Tangents and principal rotations

For a fixed active set, the principal stress derivative is
`J = I-C G^T (F C G^T)^-1 F`. Principal rotations contribute the spectral
divided differences `(sigma_i-sigma_j)/(sigma_trial_i-sigma_trial_j)`.
Only an unresolved eigenvalue gap at the scale of floating-point roundoff
uses the repeated-root limit. A stress-relative 1e-10 gap cutoff was too coarse:
post-regression review found a distinct 1e-8 kPa pair whose shear tangent was
17307.7 instead of approximately 9230.8 kPa. The cutoff now uses 64 machine
epsilons and the close-root finite-difference regression passes.

Tangent columns are **physical tensor** strain components `xx,yy,zz,xy,yz,zx`
(or `xx,yy,xy` in 2D), not engineering shear. Nonassociated tangents are not
assumed symmetric; CG is not appropriate for a later generic coupled Jacobian.
On a branch boundary the returned tangent is one generalized selection;
one-sided directional limits are tested separately.

## Histories and failure diagnostics

`PlasticState` copies and freezes full strain/plastic-strain/stress tensors.
Each trial starts from accepted epsilon_p; it creates a candidate without
modifying its parent. `commit_trial` verifies the exact parent fingerprint;
`discard_trial` returns the identical parent object. Versioned JSON restart
retains the accepted tensors and counters. Equivalent plastic strain is an
accumulated deviatoric increment diagnostic; c/phi do not harden with it.

Returned-stress-scaled yield, constitutive and complementarity residuals must
meet 1e-8; plane stress also checks the out-of-plane stress constraint on that
physical scale. Plastic work is reported with the model's sign convention.

Some trials have no admissible or unique response under this exact model:

- With psi=0 plastic flow is isochoric. Mean trial stress above the tensile
  apex c*cot(phi) cannot be removed by that flow. The code raises
  `NO_ADMISSIBLE_RETURN` and preserves history, rather than snapping to an
  incompatible apex. This is not a global collapse classification.
- A zero-cohesion dilatant plane-stress point can have multiple thickness/
  plastic histories even when its stress is zero. It raises
  `NONUNIQUE_PLANE_STRESS`; no arbitrary history is chosen. Isochoric zero-
  strength cases with a unique thickness constraint are tested separately.
- Singular thickness condensation or uncertified local residuals also raise.

## Independent evidence

The 3D oracle enumerates every principal active set of up to three out of six
surfaces, independently of the production ordered-face/ridge logic. The plane-
stress oracle brackets thickness strain and uses a scalar root around that
independent 3D oracle, independently of the production augmented active solve.
The test set includes 600 randomized trial classifications, analytic triaxial
compression/extension and pure shear, hydrostatic/apex/zero-strength cases,
repeated-root rotations, smooth and one-sided nonsmooth derivatives, close
distinct roots, nonzero-history plane-state updates, unloading/reloading,
discard/commit/stale-parent guards and bitwise restart consistency.

Manufactured nonsmooth bases use their exact known stress. Differencing a
few-ulp error in a rounded base and dividing by an extremely small strain step
would otherwise pollute a zero derivative. Step sizes are recorded and the
1e-5 directional threshold is unchanged. Earlier unsuccessful probes remain
in the phase evidence. Rotated symmetric output tensors are explicitly
symmetrized instead of weakening external input symmetry validation.

Final evidence and post-regression review: `validation/elastoplastic/P3/`.
P4 and later remain pending; no VBA or distributed workbook changes.
