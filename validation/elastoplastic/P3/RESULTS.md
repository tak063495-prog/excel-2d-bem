# P3 — PASS (2026-12-04)

Final implementation: `eda1fcd`; final reproducibility-input commit/run:
`16f27eb`. Baseline main: `6b49cc8` (P2). Reproduce:

```powershell
.venv\Scripts\python.exe source/elastic_bem_unified/verify_constitutive_mc.py
```

27 cases passed. The five independent active-set groups classify 600 trials:
574 admissible stress returns agree to maximum relative 7.300e-15; 26 trials
are independently diagnosed inadmissible, preserve history, and are not called
converged states. Group RNG states and representative successful/diagnosed
inputs are stored in `inputs/`.

Analytic triaxial compression/extension at psi=0/10/30, shear/Tresca,
hydrostatic compression, admissible apex returns and zero-strength cases pass.
Independent scalar-thickness roots agree with plane-stress updates to about
2.31e-13 kPa in the recorded fixtures. Repeated-principal rotations, accepted
history restart, unloading/reloading and stale-trial refusal also pass.

Smooth directional tangent relative errors are <= 3.568e-9. One-sided branch-
boundary derivative error is <= 5.508e-10 at recorded strain steps 1e-8/5e-9.
The close-but-distinct 1e-8 kPa principal pair passes a separate locally scaled
finite-difference check (maximum relative error 1.935e-6 < 1e-5). Constitutive,
yield, complementarity and plane-stress constraints use the returned physical
stress scale and 1e-8 gate. Process peak working set: 77,549,568 bytes.

`verify.py` was freshly rerun and passed. All twelve pre-existing numerical
module hashes are unchanged from P2, so their prior complete source/gravity/
elastic evidence is retained. The new constitutive module is not yet wired
into model.solve_model; that is P4.

## Post-regression static review and fixes

After the initial complete constitutive run, reviewed surface/flow signs,
principal ordering, complementarity, ridge/apex feasibility, target spectral
rotations, repeated-root limits, simultaneous plane-stress equations and Schur
condensation, nonuniqueness refusal, residual scales and immutable history
transactions. Found and reproduced an overbroad repeated-root cutoff giving a
wrong shear tangent. Fixed it at floating-point resolution, added the dedicated
close-root test, tightened physical plane-stress/residual checks and the strain-
scaled thickness-uniqueness check, and reran the entire constitutive suite.

The final complete rerun passed. Re-read those fixes and checked the final
thirteen numerical module hashes against `report.json`; no unresolved defect
was found in the changed scope. Earlier rotation-roundoff failure, unsuccessful
finite-step derivative probes and the pre-review passing run remain separately
recorded; no tolerance was relaxed to turn them into PASS.

This is exact MC without tensile cutoff in the documented parameter domain.
No-admissible-flow and nonunique-thickness cases raise explicit diagnostics,
not collapse or success. P4–P19 are pending. VBA/XLSM/distribution ZIP unchanged.
