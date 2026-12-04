# P6 adaptive support implementation

Status: validation in progress in PR #9. No P6 main merge or release claim.

Enable with `adaptive_support: {"enabled": true}` and use a P5 reduced
nonlinear method. Defaults are `reduced_lu`, 8 refinement levels, 256 cells,
Gauss order 2 training monitors, 8 independent audit samples, 24 independent
response probes, and boundary alignment. The yield/path and response limits
are at most 0.01. Quadrature and physical equilibrium gates remain separate.

The initial support partition covers the entire MC region, with one material
state per cell. Convex triangles/quadrilaterals are supported in 2D. A simple
nonconvex polygon is triangulated and containment is verified by clipped areas,
not only vertex or center membership. 3D hosts retain the P4 convex planar
restriction. Tetrahedra and convex eight-vertex supports can be subdivided.
All material points, including elastic and previously plastic points, remain
in the partition. Exactly zero source potentials are omitted from field
integration; their constitutive states and IDs remain in the ledger. The
nonlinear unknown system is still dense over the full support partition.

Monitoring reconstructs the strain history at interior off-center points and
independently integrates each material point over every accepted load. Both
yield violation and constitutive stress mismatch are checked. Gauss training
points and independently placed audit points are distinct; quadrilaterals use
complete corner-sample symmetry orbits to avoid a preferred refinement direction.
The stress variation chooses a direction for graded box/quad subdivision.
Independent response probes check displacement, stress, and cumulative signed
plastic work under subdivision. Plastic work is the cell-collocated estimate
`sum(volume * stress_new : delta_plastic_strain)`; it is never clamped.

These finite samples plus quadrature error estimates are not a rigorous upper
bound on yield violation everywhere. Perfectly plastic localization can depend
on the support discretization. The output reports this accuracy scope and
retains refinement and response histories. A finite cell/level budget can
produce UNDETERMINED even when the fixed-grid nonlinear solve converges.

Each refinement retains a central child with the old material-point ID and
location. The entire accepted load path, including unloading, is replayed on
the candidate grid from the virgin initial state, followed by equilibrium at
the requested load. It does not initialize new points as virgin material at
the current load. Previous accepted models, states and work ledgers remain
immutable in the checkpoint archive. No projection of old plastic strain or
discarding of historical plastic points is performed.

In 2D, support endpoints on the outer or bonded boundary subdivide that
boundary. Geometry and prescribed field polynomials are restricted to each
child's parameter interval. Interface cuts propagate to the other material.
Curved elastic neighbour geometry is preserved. A changed boundary invalidates
the fixed elastic LU bundle; support-only changes reuse it. The local source
term remains in all stress/strain maps. Batched constant source maps integrate
all tensor bases on closed support surfaces with two consecutive quadrature
refinement checks and the original displacement/stress tolerances.

`AdaptiveSolver.trial` computes a private candidate;
`commit(parent, trial)` validates its parent fingerprint. Checkpoints include
all replay frames, point IDs, partitions, signed work and prior versions.
`restore` checks fingerprints, model/configuration identity, load-history
prefixes, material counters and final physical equilibrium. Failed quadrature,
nonlinear iteration, support budget or memory checks preserve the last accepted
state and fields, and are classified UNDETERMINED, never collapse.

NPZ files additionally carry `adaptive_history_json`,
`region_i_plastic_state_points` and `region_i_plastic_point_ids`. The existing
saved source representation supports independent `evaluate_fields.py` calls.

Validation entry points are `verify_adaptive_geometry.py`,
`verify_adaptive_matrices.py`, `verify_adaptive_boundary.py`,
`verify_adaptive_history.py`, `verify_adaptive_patches.py`, and
`verify_adaptive_column.py`. Results belong to
`validation/elastoplastic/P6`. The column reference is independently derived
from one-dimensional equilibrium, zero lateral strain and Tresca clipping;
it does not call the production return map or source kernels. Its uniform
support comparison uses the same boundary interpolation and quadrature rules.
