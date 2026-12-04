# P4: fixed-support dense coupling

`elasticbem.elastoplastic.DenseElastoplasticProblem` solves the boundary unknowns
and constant support-cell eigenstresses together. `solve_model` selects this
path only if a region explicitly requests `material.model: mohr_coulomb`.
Existing elastic JSON and the four-item solve return value remain supported.

For scaled boundary variables z and cell eigenstress p=P/E, the residual is

```
A z - Q p - load_factor b = 0
p - C epsilon_p(L z + R p + load_factor epsilon_known; accepted_history)/E = 0
```

Q is the P2 continuous source displacement at boundary collocation points;
R contains source strain at cell centers. The source strain includes its local
distribution correctly through P2. The constitutive state uses full 3D stress
and plastic strain in both 2D formulations; plane stress solves thickness strain.
The Jacobian uses the P3 exact MC tangent and a nonsymmetric dense solve.
Production P4 does not eliminate A. Independent validation eliminates A with
direct solves and uses separately computed volume moments and active-set MC.

The accepted history is immutable. Every Newton/line-search iterate starts
from the same accepted material state. A trial can be committed only against its
parent fingerprint. Failed increments retain the previous accepted fields,
factor, and history and are classified UNDETERMINED, with no collapse claim.
Versioned JSON restart includes the model signature and history checksum;
restore also checks physical equilibrium, stress consistency, and yield limits.

After numerical convergence, a fresh source/field evaluation checks boundary
and material residuals <=1e-8 and global reaction/body-force balance <=1e-7.
Boundary residual normalization uses the sum of norms of H u, G t, body and
plastic terms: using the norm of their cancellation falsely amplified roundoff
in unloaded elastic portions. This was corrected before acceptance.

## Input and scope

Each MC region requires `plastic_support: [{vertices: [...], degree: 0}, ...]`.
Cells must not overlap, must remain inside their material, and must exactly
cover it. P4 MC host boundaries are planar and convex. Elastic neighbors retain
the pre-existing geometry support. General nonconvex/adaptive support and
off-center yield monitoring belong to P6; incomplete partitions are rejected.
P2 polynomial source degrees 1/2 are available independently but are not silently
interpreted as P4 constitutive interpolation. Plastic FMM and hydraulic requests
are explicitly rejected at this stage.

The one-cell nonuniform mixed-material shear/compression example does not meet
the physical force gate on its coarse boundary mesh (about 1.51% imbalance).
It is retained as a rejection regression, not accepted as an accurate solution.
The passing mixed-material examples exercise uniform compression with interface
continuity; general nonuniform spatial convergence is not inferred from them.

`load_steps` contains nonnegative scalar factors multiplying the original
prescribed boundary values and gravity. Steps may decrease for unloading.
Default nonlinear tolerance is 1e-12; configurable values cannot exceed 1e-10.
Memory and unknown-count guards apply to the dense coupled matrices.

Solved meshes carry their accepted sources, so ordinary `fields` returns the
combined boundary/gravity/plastic field. Quadrature error budgets include all
sources. On a support face displacement is continuous and available; stress
requires a specified side and is returned unavailable with an explicit code.
This does not certify absence of off-center yield or continuum convergence.

NPZ contains each source cell/P, accepted factor, and versioned full history.
`evaluate_fields.py` reconstructs the sources and scales gravity by the saved
factor. The existing boundary CSV/VTK fields remain physical u and traction;
JSON also records material states and nonlinear failure details.

## Self-face refinement

The coupled 3D assembly exposed insufficient angular refinement for boundary
collocation points close to a support-triangle edge. On an exact planar self
face the radial Jacobian cancels Kelvin 1/r, leaving a polynomial of degree<=2.
Three radial Gauss points are exact for that factor; angular Gauss order now
refines independently through 384. Two successive refinements must still meet
the original tolerance. No failed result is used in coupling.

Reproduction and measured results are under `validation/elastoplastic/P4/`.
