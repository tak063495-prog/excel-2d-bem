# P6 results

PASS — 72 named checks/groups. Numerical column execution: `e047137`; geometry-failure follow-up and final review: `ee26999cf8f6`.

The final adaptive grid has 27 supports; the uniform reference has 81. The accepted load path is 0.5 → 0.2 → 0.5. Gravity acts along the first coordinate in a unit column; E=30000 kPa, nu=0.3, gamma=20 kN/m³, c=2 kPa, phi=psi=0. The independent reference uses 1D equilibrium, zero lateral strain, Tresca clipping and scalar quadrature, without the production return map or source kernels.

| Final-grid load prefix | displacement error | stress error | plastic-work error | top displacement error |
|---|---:|---:|---:|---:|
| [0.5] | 0.001199836% | 0.3039445% | 0.01524156% | 0.0007998505% |
| [0.5, 0.2] | 0.002727253% | 0.6844084% | 0.01524156% | 0.001853705% |
| [0.5, 0.2, 0.5] | 0.001199836% | 0.3039445% | 0.01524156% | 0.0007998505% |

Adaptive versus uniform relative differences: u=6.132e-13, stress=6.883e-13, work=1.019e-12. All are below 1%. Plastic work is a signed cell-collocated estimate; its 2D units are kN (energy per unit out-of-plane thickness).

Every published final-grid frame was separately rechecked at every boundary/material point using the original full P2 numerical source integration. Maximum column boundary residual: 9.611e-13. Boundary/constitutive/local limits remain 1e-8 and force balance remains 1e-7. Old point IDs, archived checksums and work were preserved.

| Regression | named checks | result |
|---|---:|---|
| [geometry](geometry/report.json) | 9 | PASS |
| [matrices](matrices/report.json) | 13 | PASS |
| [boundary](boundary/report.json) | 5 | PASS |
| [history](history/report.json) | 12 | PASS |
| [patches](patches/report.json) | 2 | PASS |
| [analytic_sources2d](analytic_sources2d/report.json) | 17 | PASS |
| [baseline](baseline/report.json) | 4 | PASS |
| [P5 compatibility](p5_compatibility/report.json) | 8 | PASS |
| [nonuniform column / uniform81](column_certified/report.json) | 1 | PASS |
| [final-grid full history and full P2 audit](column_certified/history_audit.json) | 1 | PASS |

The matrix checks include 72 independently integrated logarithmic line scenarios. The source tests include P2 and independent refined-volume comparisons, displacement finite differences, face/corner continuity, 1e6 coordinate shifts, nonunit logarithmic reference length for source primitives, arbitrary gravity direction and coupled gravity loading/unloading. The 3D plastic patch agreed with the independent principal active-set oracle to 8.39e-8 relative stress; subdivision responses differed by at most 7.01e-8.

The complete 3D plastic patch ran on 1fbccad. Executable AST checks show unchanged 3D source/assembly/field arithmetic; new caches are separately bitwise-tested against fresh replay/monitoring. Default P4 source hooks inline to the original physical checks, and P5 compatibility was rerun after those hooks. The last geometry-guard fix affects only error paths; its successful path AST is unchanged and its three fault locations were rerun.

Exploratory bending/cubic runs failed equilibrium or finite support budgets and were never accepted as converged. Earlier thin-strip source quadrature and an underresolved independent volume oracle were corrected using exact line primitives and independently refined volume partitions. Interrupted comparative runs are listed in [interrupted_comparative_runs.json](interrupted_comparative_runs.json), with completed prefixes only; they are not PASS results.

The post-regression static review found and fixed generated-geometry failure handling. After its regression, the second review found no additional defect within the reviewed/tested scope. See [final_static_review.json](final_static_review.json) and the executable [numerical-path equivalence checks](static_equivalence.py).

Reproduce with Python from the repository root (BLAS thread limit 1 is enforced by the scripts):

```powershell
python source/elastic_bem_unified/verify_adaptive_geometry.py
python source/elastic_bem_unified/verify_adaptive_matrices.py
python source/elastic_bem_unified/verify_adaptive_boundary.py
python source/elastic_bem_unified/verify_adaptive_history.py
python source/elastic_bem_unified/verify_adaptive_patches.py
python source/elastic_bem_unified/verify_analytic_sources2d.py
python source/elastic_bem_unified/verify_adaptive_column.py --out validation/elastoplastic/P6/column_certified
python source/elastic_bem_unified/verify_adaptive_column.py --audit-history --out validation/elastoplastic/P6/column_certified
python validation/elastoplastic/P6/static_equivalence.py
```

Baseline and P5 compatibility used their existing runners with output redirected to P6/baseline and P6/p5_compatibility; the latter used --quick (all eight 2D cases). P6 code does not change elastic baseline arithmetic. The historical missing migration reference remains explicitly identified in the baseline report.

Limitations:

- finite independent monitors are not a rigorous continuum yield bound.
- perfectly plastic localization may depend on support discretization.
- full-path reanalysis can change old-grid approximations; immutable old versions are archived.
- dense full-partition unknowns and P4 memory limits remain; P7 acceleration and P8/P9 benchmarks/release are pending.
- 3D MC hosts retain convex planar restriction; no 3D nonconvex claim.
- timings are execution records, not calibrated speed comparisons.

P7–P19 remain pending. This is a P6 implementation gate, not a dry or hydraulic release claim.
