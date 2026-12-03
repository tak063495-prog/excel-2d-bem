# P2: polynomial eigenstress on closed support cells

This stage is a source-integral API; it does not yet implement Mohr–Coulomb
constitutive updates or a coupled plastic solve. Existing model JSON continues
to reject a request for an unimplemented material model.

## Geometry and coefficients

`SupportCell` accepts a strictly convex CCW triangle/quadrilateral in 2D, or
the convex hull of 4/8 vertices in 3D, with outward triangular boundary faces.
The 8-vertex cell is explicitly a convex-hull polyhedron, not a general mapped
bilinear hexahedron. Nonconvex/curved supports are outside this implementation.
`validate_supports` rejects positive-volume overlap (normalized geometry
tolerance 1e-10), permits shared faces/edges, and requires one material-region
tag and dimension. A model-level caller must also ensure cells stay inside
their host material; coupling to a host model is P4.

`PolynomialStress(center, coefficients)` represents the full symmetric
`P=C:epsilon_p` tensor by monomials of total degree 0, 1 or 2 about its center.
Coefficient units are kPa/m^degree. `recentered(new_center)` uses the binomial
translation, keeping mixed quadratic terms. Integration evaluates differences
in the support frame, avoiding reconstruction of large absolute coordinates.
Input/output positions and polynomial centers remain absolute.

## Self stress without a hypersingular volume quadrature

With fixed material C, source derivative and outward cell normal, integration
by parts gives

```text
Q_u(xi) = integral_K (partial_source U):P
        = integral_boundary_K U (P n) - integral_K U div(P).
```

For degree <= 2, `q=div(P)` is constant or linear. At each target, decompose
`q(y)=q0+q1(y-xi)`. For the homogeneous degree-m part, m=0 or 1:

```text
3D: integral_K U q_m = integral_boundary_K (r.n) U q_m / (m+2).
2D: integral_K U q_m = integral_boundary_K (r.n)
                         [U q_m/(m+2) - A q_m/((m+2)(2+m))],
    A = -(3-4 nu_eff) I / [8 pi mu (1-nu_eff)].
```

The target-gradient volume potential has homogeneous kernel degree `1-d`,
so its divisor is `m+1`, not `m+2`. Evaluating that integral directly avoids
differentiating target-dependent decomposition coefficients twice. The final
source stress is `C:sym(grad Q_u) - chi_K P(xi)`. Thus the constant-P self
term never requires division by zero in a degree-zero stress Euler identity.
The weak boundary representation and the explicit local subtraction retain
the distributional self contribution. Independent free-expansion and full-
restraint tests verify it rather than assuming that a differentiated ordinary
volume kernel already contains it.

Plane strain retains Pzz in the local subtraction and reconstructs sigma_zz.
For plane stress the effective in-plane eigenstress is
`Pbar_ab=P_ab - nu/(1-nu) Pzz delta_ab`; sigma_zz is zero. This is an explicit
source condensation, beyond changing the elastic effective Poisson ratio.
Out-of-plane plastic shear in a 2D model is rejected.

## APIs and quadrature

- `source_fields` returns displacement, gradient, strain, stress and accuracy
  reports for a single cell. Exact support-face stress is ambiguous and must be
  requested as a specified interior/exterior limit.
- `source_displacement` evaluates the continuous displacement on faces, edges
  and corners too, using weak self quadrature. It is the boundary-load API for
  later coupling. Zero-area Duffy fans at exact corners are removed before
  kernel evaluation.
- `support_fields` sums nonoverlapping supports, preserving local stress
  contributions separately on each side of a discontinuous P field.

Two successive refinements must satisfy the prescribed displacement/stress
tolerances. An exhausted point budget or refinement limit raises; it is not
certified as a successful value. Initial point-budget failures are retained in
the evidence. The budget was increased to finish strict refinements, while
kernel tensors are evaluated in chunks of 16,384 points to bound memory. No
accuracy tolerance was relaxed. Generic refinement differences are estimates;
they do not certify arbitrary geometries without convergence studies.

## Independent evidence

`verify_plastic_integrals.py` integrates `(partial_source U):P` through signed
Duffy **volume** pyramids. Its Kelvin formula is independent of the production
kernel; source derivatives use complex step. It uses neither the production
surface identity nor its local-stress formula. Target finite differences of
the converged independent volume integral check self gradients/stress. Plane-
stress condensation is also checked by a free-eigenstrain patch with nonzero
out-of-plane eigenstrain.

Each triangle/quad/tetra/8-vertex box is tested at degrees 0,1,2; 2D plane
strain/stress and 3D are included. Additional tests check exact eigenstrain
patches, full restraint, continuous cell subdivision, basis/coordinate shifts,
traction limits across continuous and discontinuous cell faces, exact-face/
corner displacement and invalid geometry/budget refusal. The reference's own
angular convergence is checked; coarse failed references are retained and
refined rather than accepted by weakening the error gate.

Final phase status and the post-regression static review are recorded in
`validation/elastoplastic/P2/RESULTS.md` when complete. P3 and later remain
unimplemented at this stage; VBA/XLSM/distribution ZIP are unchanged.
