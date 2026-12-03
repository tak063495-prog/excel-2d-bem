# P0 — PASS (2026-12-04)

Implementation and tests: `69a6b91974823910d790a15f3ddc0c99a8aed986`.
Numerical source hashes are in `report.json`; they were checked against the
working tree again after the run. Baseline: `32c8d4c`.

Reproduce from repository root:

```powershell
.venv\Scripts\python.exe source/elastic_bem_unified/verify_phase0.py
```

The three existing scripts passed with their original assertions and
tolerances. Additional checks: all 12 checked-in examples, 9 translated
single/bonded models (2D plane strain/stress and 3D, constant/quadratic),
invalid material data, and a translated 2D FMM with actual far interactions:
23 additional cases, all PASS. Public mesh vertices and interior report
coordinates remain in the input coordinate system.

3D far-field comparison: 56 far pairs; p4 relative error 4.65515e-6, p6
5.69796e-8 (required p6 < 1e-6 and improvement over p4). The fine curved
tri6 test also passed its original < 0.001 kPa interior-stress requirement.
The detailed output, environment, run time and sampled process-tree peak RSS
are stored in `report.json` and `logs/`.

Initial failures are retained in `initial/`: Windows temporary NPZ handle
cleanup and translated self-DE coordinates. Initial RSS values measure only
the venv launcher and are **invalid** memory measurements. Final RSS includes
the interpreter child. Existing historical Linux validation JSON files were
untracked; current checks regenerate the three script outputs. The unrelated
historical migration comparison remains unverified because its producer and
legacy reference inputs are absent; it is not counted as a passed test.

## Static review after regression

Reviewed the complete numerical diff again after all four script runs:
geometry interpolation and derivatives, area/volume orientation, computational
frame creation/cache, dense blocks, FMM tree/near/far frames, field-point
conversion and world-coordinate reports. Confirmed that mesh connectivity and
field numbering are unchanged; target/source coordinates are transformed
together; interior points are translated exactly once; the logarithmic
reference length and material constants are unchanged; no self-distance
cutoff, kernel zero-distance guard, solver tolerance or regression threshold
was weakened. Audited equation/traction signs in `docs/elastoplastic_bem/P0_AUDIT.md`.

No unresolved defect was found in this change during that review.
This is evidence for the tested elastic baseline, not certification of future
plastic/hydraulic phases or arbitrary numerical inputs. P1–P19 are pending.
