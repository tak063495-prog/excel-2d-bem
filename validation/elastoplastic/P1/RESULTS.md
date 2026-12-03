# P1 — PASS (2026-12-04)

Implementation: `c523444`; numerical source hashes in `report.json` were
rechecked after both regression suites. Baseline main: `72793b2` (P0).
P8 reference documents supplied by the user were incorporated from `7ba3f9c`.

Reproduce from repository root:

```powershell
.venv\Scripts\python.exe source/elastic_bem_unified/verify_gravity.py
.venv\Scripts\python.exe source/elastic_bem_unified/verify_phase0.py
```

The second command reruns the elastic baseline; the saved P1 execution is in
`elastic_regression/` so the prior P0 record was not overwritten.

- 18 gravity cases passed: independent volume integration in both 2D plane
  states and 3D; inside/outside/corner/near-face targets; gradient comparisons;
  quadratic self-weight columns and unequal-density bonded layers; 1e6
  translations; constant-element interior mesh convergence; gamma-zero exact
  compatibility; invalid inputs; default gravity orientation; saved NPZ/CLI
  interior reevaluation.
- The independent numerical volume reference itself was refined. Displacement
  differences satisfy 1e-8 relative, gradient differences 1e-6 relative. No
  production surface homogeneity identity is used in that reference.
- Quadratic column displacement errors are below 1e-8 m and stress errors
  below 1e-3 kPa, including points 1e-5 m from a side. Their global force
  imbalance satisfies the proposed 1e-7 relative gate in 2D and 3D.
- Constant-element center stress errors decrease from 0.306 to 0.114 kPa in
  2D and 0.312 to 0.103 kPa in 3D as n=2 -> 4. Their coarse-mesh force errors
  remain about 0.17% at n=4: convergence evidence, **not** a claim that coarse
  constant elements meet the quadratic 1e-7 force gate.
- All three original elastic scripts and the additional 23 P0 cases passed
  again, including 3D far-FMM and fine curved tri6; thresholds unchanged.

`initial/` retains the first failed constant-element near-boundary experiment.
That unresolved 10-micrometre near-boundary stress estimate is not relabeled
PASS; see `docs/elastoplastic_bem/P1_GRAVITY.md` for the separate interpolation
and point-budget limits. New source terms do not bypass the existing refusal
to certify an unconverged quadrature estimate.

## Static review after both regression suites

Re-read every numerical diff against P0 after both suites completed and
matched all ten numerical module hashes to the tested files. Checked body-force
units/direction normalization, logarithmic area sign/coefficient, target
gradient coefficient one, RHS sign `H u-G t=f_g`, plane-state stress assembly,
region-specific weights, exact coplanar-face removal, nonrepeating self-order
refinement, unchanged interface unknowns, output resultants and saved-state
reconstruction. No unresolved defect was found in the changed scope. No
existing tolerance, self-distance cutoff or kernel guard was weakened.

This stage implements constant gravity only. Plasticity and hydraulic phases
are pending. FMM still accelerates the existing boundary operator; the new
known gravity source remains direct until P7. Timings/RSS are recorded on a
shared Windows machine and are not a performance-speedup claim. VBA/XLSM/ZIP
are unchanged.
