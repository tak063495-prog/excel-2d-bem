# P5 regression and final static review: PASS

Final numerical implementation: `442bbb2` (full SHA and exact module hashes are
in each report). All final reports use the same 16 tested numerical modules.
`final_static_review.json` also records canonical LF hashes matching committed
Git files; raw Windows working-tree hashes can differ only by line endings.

## Executed checks after fixes

| Check | Result |
|---|---|
| Full vs LU / matrix-free reduction: two 2D states and 3D, mixed and two-cell models | 9/9 PASS (`report.json`) |
| Direct reduced gravity coupling: yielding plane strain / elastic plane stress | 2/2 PASS (`coupled_gravity/`) |
| Nonassociated 3D, phi=25 / psi=10, independent direct-volume source maps | PASS (`independent_volume3d/`) |
| Original elastic / actual far FMM / curved 3D / edge scripts | 4/4 scripts PASS (`elastic_regression/`); edge script has 23 cases |
| Gravity independent references, columns/layers and I/O | 18/18 PASS (`gravity_regression/`) |
| Polynomial plastic sources and singular/face patches | 40/40 PASS (`plastic_source_regression/`) |
| Extracted decode/action/pre vs actual pre-P5 source, 12 model variants | 12/12 PASS, bitwise (`boundary_action_audit/`) |
| Public action malformed-input guards | 8/8 PASS (`boundary_input_audit/`) |
| Full/default and potential-only Kelvin kernels vs committed source | 12/12 PASS, bitwise (`kelvin_potential_audit/`) |
| Final post-regression static review | PASS (`final_static_review.json`) |

Main and coupled-gravity maximum relative full/reduced differences were
5.7532e-11 in boundary unknowns, 4.3926e-13 in stress and 1.4701e-12 in plastic
strain history (gate 1e-6). Maximum tangent directional error was 2.2235e-8
(gate 1e-5). Rejected histories and saved/restored continuations were checked
bitwise. LU factorization count remains one across increments; matrix-free count
is zero, with no explicit global A or reduced Jacobian array.

Worst accepted physical residuals across main, gravity and extra 3D checks were
boundary 1.1074e-11, constitutive 4.0413e-11, local 4.4380e-15, force imbalance
1.2055e-8. Original gates 1e-8 / 1e-7 were not changed. The nonassociated 3D
volume-map comparison gave stress difference 1.8580e-14 and directional tangent
error 7.4402e-13; its final physical checks use production surface integrals.

## Findings and fixes

The initial 2D and complete 3D suite passed, but an added gravity-column test
exposed INNER_TANGENT_UNMET: Jv used the inexact outer residual inverse tolerance,
which was too loose for its 1e-9 Krylov solve. Jv now uses fixed 1e-13 inverse
actions; adaptive accuracy remains only in residual evaluation, followed by a
strict final recomputation and independent physical checks. The failing gravity
report is retained at `coupled_gravity/initial_report.json`.

Review also reproduced extra unknowns / nonfinite input being accepted by the
new public action API. Exact count, real/finite data and all-region field checks
now reject those inputs. `boundary_input_audit/initial_report.json` is retained.
The first action-reference fixture used an underconstrained 2D constant-element
n=1 block; old code correctly rejected it. The final fixture uses the original
n=2 examples, and `boundary_action_audit/initial_fixture_report.json` records the
fixture error rather than hiding it.

Plastic/gravity potentials previously computed traction kernels/gradients they
discarded. The optional potential-only path skips that work. Default kernel
arithmetic is unchanged by AST comparison, potential arrays are bitwise equal
to old code in 12 conditions, and all independent P1/P2 regressions were rerun.
No quadrature formula, refinement, point budget or tolerance was relaxed.

`before_review_fix/`, `initial_quick/`, and the ephemeral candidate audit folders
preserve intermediate evidence. Candidate reports are not substituted for the
final production-file reruns listed above. The complete main suite, original
elastic suite, gravity and plastic-source suites were all rerun after the fixes.

## Final review and limits

After all reruns completed, review rechecked H u-G t and shared-interface
scaling, S=L A^{-1}Q+R, retained self/local terms, nonsymmetric solves, fixed Jv
accuracy, true inner residuals, immutable parent histories, late-failure rollback,
restart/cache ownership, and input checks. No unresolved finding remains in P5
scope. Exact executed module hashes agree across every final report.

The main 3D comparison takes 681.1 s in this final execution, including the full
reference and both reduced paths; full reference assembly takes 200.9 s. Reduced
3D constructors intentionally reuse fixed Q/R from that reference while rebuilding
the elastic action and L (LU 10.2 s, matrix-free 8.9 s). Both modes assemble fresh
sources in 2D. An additional 3D test uses independent volume maps. These shared-
machine single runs are not a calibrated performance comparison or speed claim.

Matrix-free covers global A and the reduced Jacobian; per-region boundary
operators and L/Q/R remain dense. Conservative dense guards and P4's fixed,
planar convex MC support scope remain. Adaptive support, plastic FMM, SRM and
hydraulic coupling remain later phases.

Reproduce using `verify_elastic_elimination.py`, `verify_reduced_gravity.py`,
`verify_reduced_volume3d.py`, `verify_boundary_actions.py`,
`verify_boundary_inputs.py`, `verify_kelvin_potentials.py` under
`source/elastic_bem_unified/`, with `.venv/Scripts/python.exe -u`. P0/P1/P2 runner
OUT paths were redirected into the named P5 subdirectories. Each input, command,
environment, elapsed time, peak working set and per-case result is recorded.
