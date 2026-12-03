# P0 audit: elastic Python baseline

Scope: `source/elastic_bem_unified`, starting at `32c8d4c`.
VBA, XLSM and distribution ZIP are outside this change.

## Equation and component audit

- `material.kernels`: `r = source - target`, outward source normal. U has
  displacement index first and force index second; D's third index contracts
  with the source normal to give the double-layer traction kernel T.
- `material.gradients`: derivatives are with respect to the **target**
  coordinate, not the source. Central-difference checks in `verify.py` cover
  both U and T, all directions, both 2D plane states and 3D.
- `operators.blocks`: self T acts on the interpolated displacement minus the
  target displacement. Dense and FMM subsequently add the diagonal correction
  that annihilates constant displacement. `H` consequently includes the jump
  contribution; another `0.5 I` must not be added by an extension.
- `Dense.apply(t,u)` and `FMM.apply(t,u)` return `G t + H u`.
  `model.solve_model.apply` deliberately calls `op.apply(-t,u)`, giving the
  physical residual `H u - G t`. A positive volume displacement source belongs
  on this equation's right-hand side. The old known-data RHS is its negative.
- `model.decode`: each exterior displacement-prescribed component contributes
  an unknown scaled traction; traction-prescribed components contribute an
  unknown displacement. A bonded pair shares displacement and opposite
  tractions and contributes two regions' equations. The preconditioner is the
  corresponding block pseudoinverse; it changes neither the residual nor the
  physical interface signs. Connected components must constrain all rigid modes.
- `precision.fields`: displacement is `integral(U t - T (u-u_ref)) + u_ref`.
  Stress is C times the symmetric target derivative. Existing material has no
  eigenstrain and therefore no `-C:epsilon_p` term; P2 must supply and independently
  verify that local contribution. Plane strain reconstructs sigma_zz; plane
  stress sets it to zero by the condensed Lamé parameter.

## Baseline defects and remediation

1. The Windows failure-output test leaves `np.load`'s ZIP handle open when
   deleting its temporary directory. Use a context manager, preserving every
   original assertion and tolerance.
2. The Python solver still evaluates self-DE kernels in absolute coordinates.
   A valid 2D unit box translated by 1e6 produces coincident coordinates.
   Region-local integration coordinates are required for both boundary and
   interior evaluation. Public input/output coordinates must remain absolute.
3. `verify_fmm3d.py` assumes the untracked `validation/` directory already
   exists. Create its output directory so standalone reproduction works.

## Evidence boundaries

`verify_phase0.py` records the three existing scripts, all twelve checked-in
examples, additional translation cases, invalid input checks, thread settings,
source hashes, timings and process-tree sampled peak RSS. Initial failures and
the final run are kept separately. Timings on this shared Windows machine are
reproduction observations, not a speedup claim.
The first-run RSS values measured only the Windows venv launcher and are
invalid as solver memory measurements. The final runner measures the full
process tree; only those final values may be used for memory observations.

The historical Linux `validation/*.json` files were never checked in. The three
current script outputs are regenerated. `migration_regression.json` has no
checked-in producer or legacy reference payload and remains unverified; this
P0 report does not claim to reproduce that historical comparison. Numerical
release or legacy compatibility claims requiring it need separate evidence.
