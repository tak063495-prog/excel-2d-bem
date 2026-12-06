| geometry | case | condition | status | F | limit? | slide/open/n at peak | force residual | path s | vs reference | note |
|---|---|---|---|---|---|---|---|---|---|---|
| planar | Case1 | cut-off (reference) | PLATEAU | 1.050268 | yes | 77/10/87 | 2.3e-06 | - | LE -3.67% |  |
| planar | Case1 | no cut-off mc_cap | PLATEAU | 1.090258 | yes | 87/0/87 | 2.3e-07 | 0 | LE -0.00% |  |
| planar | Case1 | no cut-off closed | PLATEAU | 1.091173 | yes | 87/0/87 | 2.4e-07 | 0 | LE +0.08% |  |
| planar | Case4 | cut-off (reference) | PEAK | 2.997135 | yes | 77/8/87 | 6.5e-07 | - | LE -1.92% |  |
| planar | Case4 | no cut-off mc_cap | PLATEAU | 3.055899 | yes | 87/0/87 | 2.3e-07 | 0 | LE -0.00% |  |
| planar | Case4 | no cut-off closed | PLATEAU | 3.059910 | yes | 87/0/87 | 2.4e-07 | 1 | LE +0.13% |  |
| slope | Case1 | no cut-off mc_cap | PIVOT_LIMIT: no state at F*(1+1e-05) above F=0.644862931 | 0.644863 | no (DIAGNOSTIC) | 123/1/147 | 9.7e-06 | 1 | eSPFEM -5.17%, FEM -6.54% |  |
| slope | Case1 | no cut-off mc_cap (no march) | STEP_CAP | 0.644858 | no (DIAGNOSTIC) | 2/1/147 | 9.7e-06 | 491 | eSPFEM -5.17%, FEM -6.54% |  |
| slope | Case1 | no cut-off closed | FAILED: non-positive load factor lambda=-3.37e-12 | - | no (DIAGNOSTIC) | 147/0/147 | 1.9e-04 | 11 |  | no limit: F unbounded (last finite-looking F 839.859 at mean slip 626 mm), force residual up to 1.9e-04 |
| slope | Case1 | cut-off (reference) | FAILED: state failed the contact report | 0.581126 | no (DIAGNOSTIC) | 74/0/147 | - | - | eSPFEM -14.54%, FEM -15.78% |  |
| slope | Case2 | no cut-off mc_cap | PIVOT_LIMIT: no state at F*(1+1e-05) above F=1.18543966 | 1.185440 | no (DIAGNOSTIC) | 82/1/120 | 6.0e-06 | 1 | eSPFEM -8.81%, FEM -12.84% |  |
| slope | Case2 | no cut-off mc_cap (no march) | STEP_CAP | 1.185385 | no (DIAGNOSTIC) | 0/1/120 | 6.0e-06 | 369 | eSPFEM -8.82%, FEM -12.84% |  |
| slope | Case2 | no cut-off closed | FAILED: non-positive load factor lambda=-5.21e-12 | - | no (DIAGNOSTIC) | 120/0/120 | 2.2e-04 | 9 |  | no limit: F unbounded (last finite-looking F 855.697 at mean slip 795 mm), force residual up to 2.2e-04 |
| slope | Case2 | cut-off (reference) | FAILED: state failed the contact report | 1.051847 | no (DIAGNOSTIC) | 31/1/120 | - | - | eSPFEM -19.09%, FEM -22.66% |  |
| slope | Case3 | no cut-off mc_cap | PIVOT_LIMIT: no state at F*(1+1e-05) above F=2.33160593 | 2.331606 | no (DIAGNOSTIC) | 260/1/264 | 1.8e-05 | 3 | eSPFEM +97.59%, FEM +94.30% |  |
| slope | Case3 | no cut-off closed | FAILED: non-positive load factor lambda=-4.14e-11 | - | no (DIAGNOSTIC) | 259/0/264 | 3.6e-05 | 9 |  | no limit: F unbounded (last finite-looking F 710.894 at mean slip 79 mm), force residual up to 3.6e-05 |
| slope | Case3 | cut-off (reference) | FAILED: state failed the contact report | 0.748427 | no (DIAGNOSTIC) | 73/8/264 | - | - | eSPFEM -36.57%, FEM -37.63% |  |
| slope | Case4 | no cut-off mc_cap | PIVOT_LIMIT: no state at F*(1+1e-05) above F=2.18855902 | 2.188559 | no (DIAGNOSTIC) | 95/1/120 | 1.6e-05 | 1 | eSPFEM -3.59%, FEM -4.01% |  |
| slope | Case4 | no cut-off mc_cap (no march) | STEP_CAP | 2.188486 | no (DIAGNOSTIC) | 0/1/120 | 1.6e-05 | 371 | eSPFEM -3.59%, FEM -4.01% |  |
| slope | Case4 | no cut-off closed | FAILED: non-positive load factor lambda=-1.38e-12 | - | no (DIAGNOSTIC) | 120/0/120 | 2.3e-04 | 8 |  | no limit: F unbounded (last finite-looking F 909.553 at mean slip 803 mm), force residual up to 2.3e-04 |
| slope | Case4 | cut-off (reference) | FAILED: state failed the contact report | 1.999086 | no (DIAGNOSTIC) | 73/0/120 | - | - | eSPFEM -11.93%, FEM -12.32% |  |
