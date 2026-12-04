# P4 regression and final review: PASS

Full 2D/3D run: `c79079382bc87463aa8220b4aaa3219b8c9b173f`.
Final exception-handling fix and reruns: `65a2df69f2e215cae1de9571f63388fcb5635365`.
Exact module hashes, UTC times, Python/BLAS environment, measured times and
process peak working set are in the individual JSON reports.

## Executed checks

| Check | Result |
|---|---|
| Full dense coupling, two 2D states and 3D | 12/12 PASS (`report.json`) |
| Original elastic scripts including actual far FMM and curved 3D | 4/4 scripts PASS (`elastic_regression/`); edge script includes 23 extra cases |
| Gravity including independent volume, columns/layers, I/O | 18/18 PASS (`verify_gravity/`) |
| P2 polynomial sources and singular/face patches | 40/40 PASS (`verify_plastic_integrals/`) |
| Two-cell histories, internal face output, rejected-step saved output | 3/3 PASS (`cell_audit/`) |
| Late source-quadrature failure retains nonzero accepted state | PASS (`fault_audit/`) |
| After final fix: 2D coupling including mixed materials and I/O | 10/10 PASS (`post_static_fix/`, explicitly 2D only) |
| Final static review after reruns | PASS (`final_static_review.json`) |

The independent reference uses direct volume Kelvin moments (complex-step source
derivative), separately enumerated principal-stress MC return, and a different
global trust-region solver. Angular refinement and the reference's own physical
constitutive residual are checked before comparison. Production integration
remains boundary-only and production P4 remains monolithic.

3D measured results: source Q relative difference 6.5762e-15, source-strain R
difference 2.3325e-11, coupled stress difference 4.5980e-11. Uniform incremental
3D manufactured stress error was 8.5891e-8; worst boundary residual 1.3371e-15,
constitutive residual 3.3580e-12, force imbalance 1.2093e-8. All meet unchanged
gates. Interface displacement/traction share identical variables.

The 3D uniform run took 675.9 s including 385.3 s assembly; the separate 3D volume
comparison took 502.9 s. These are single executions on a shared Windows machine
with one BLAS thread, not a speed comparison. Optional py-spy 0.4.4 produced a
read-only profiling snapshot; it is not a runtime dependency.

## Failures and corrections

- Initial mixed-material normalization divided by nearly cancelled H u-G t.
  The denominator now includes separate H u, G t, body and source norms.
- The first reference root solver visited inadmissible MC states. The independent
  reference now uses reduced trust-region solves and certifies its final physical
  constitutive residual; infeasible reference states cannot pass.
- First full run: 3D self-face displacement refinement failed. Exact radial
  polynomial integration and independent angular refinement corrected it.
  `first_full/` retains both failures. P2's 40 cases were rerun after this change.
- Post-regression review: final quadrature RuntimeError escaped, preventing the
  accepted result from being returned. `fault_audit/initial_report.json` reproduces
  it. The fix reports PHYSICAL_QUADRATURE_UNMET and returns accepted fields/history.

`initial/`, `quick/`, `first_full/`, and the cell-audit expectation failure are
retained. A coarse nonuniform mixed shear/compression case has about 1.51% force
imbalance and is deliberately rejected; this negative test is not an accurate
solution PASS. No tolerance was relaxed; no failure is called collapse.

## Final review and scope

After the exception fix, all 2D coupling and cell/history/I/O checks were rerun.
The full 3D run was not repeated for that exception-only change. An AST comparison
verifies the entire successful numerical path is identical; no other numerical
module changed (`final_static_review.json`). Original full report is unchanged,
also under `before_static_fix/`. Review then rechecked source/local-term signs,
3D constitutive states in 2D, interface variables, quadrature budgets, restart
signature/checksum, accepted factor output, and error propagation. No unresolved
finding remains within P4 scope.

Fixed constant cells must cover planar convex MC hosts. P4 certifies cell centers,
not off-center yield or general spatial convergence. Adaptive support, plastic
FMM, SRM and hydraulic coupling remain pending later phases.

Reproduce: `.venv/Scripts/python.exe -u source/elastic_bem_unified/verify_elastoplastic.py`,
`verify_elastoplastic_cells.py`, `verify_elastoplastic_faults.py`. P0/P1/P2 runners
were invoked with `OUT` redirected into the named P4 subdirectories. Commands,
inputs, per-case results and logs accompany the reports.
