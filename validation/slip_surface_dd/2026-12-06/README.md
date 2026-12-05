# 2026-12-06 whole-surface limit by path following (T-5) — status: INCOMPLETE

All F below are read from the JSON files listed. "Whole-surface limit" is used only for a path that ended in
PLATEAU (or PEAK) with every node sliding or open (mechanism). Everything else is a DIAGNOSTIC value.

## Code (source/elastic_bem_unified/elasticbem/slip_surface_dd/)
- path.py: ClosedInterface path following (mean-slip displacement control / Crisfield arc-length).
- opening.py: OpeningInterface (tension cut-off by complementarity). follow() = mean-slip control (kept);
  follow2() = Keller pseudo-arc-length (secant incl. gap increments, psi = rms slip incr/|dlambda| of the previous
  step, growth <= 1.2), node / mean control, floor_accept (step-relative), optional cohesive zone (gc) with CHKS
  smoothing continuation (mu_path -> 0; reported states mu = 0), branch_guard, gap_weight.
  Acceptance thresholds unchanged: contact report 1e-8, force gate 1e-7 (force_balance).

## Verified
| case | method | F | reference | rel | nodes | file |
|---|---|---|---|---|---|---|
| block | follow2 arc-length | 1.4000000031 | 1.4 (analytic) | 2.2e-9 | 12/12 sliding | c2e-follow2-run1.json |
| planar c=0 phi35 | follow2 arc-length | 1.1670119 | 1.1670126 (exact) | -5.7e-7 | 86+1 open /87 | c2e-follow2-run1.json |
| planar c=0 phi5/25/35 | follow (mean slip), recheck after opening.py edits | — | exact | -9.99e-7 | 83+4/87 | c2-verify-opening-recheck1.json |
| planar Case1 c,phi (tension cut-off) | follow2 arc-length | 1.050268 (PLATEAU) | LE 1.090259 (upper) | -3.67% | 77+10/87 | c2e-follow2-run1.json |

## Added 2026-12-06 (session 3)
| planar Case4 c,phi (tension cut-off + crack_on_cycle) | follow2 arc-length | peak 2.997135; post-peak mechanism plateau 2.989445 (78+9/87) | LE 3.055901 (upper) | -1.92% (peak) | at peak 77+8/87, 1 crack (node 5) | c4b-crack-run2-peak15.json (re-checked after the control change: c4b-crack-run3-relctl.json) |

Diagnosis of the Case4 stop without cracks: diag-c4a-turning-case4.json (node 5 at the opening front toggles
closed-sliding <-> open; c -> 0 jump). Slopes with --crack: c3-slopes-f2crack-case*.json and diag-c4c-slope-*.json
(still DIAGNOSTIC; see HANDOFF_20261206.md).

## Session 4 (2026-12-06 06:2x JST)
- Correction: c4b-crack-run3-relctl / c2e-follow2-run3-relctl were not run with a relative control equation (that
  code was lost in a box replacement before commit); they are plain re-runs. Final re-check with the current code:
  c4b-crack-run5-session4.json, c2e-follow2-run5-session4.json (same numbers as above).
- Cut-end node response (diag-c5a-end-nodes-case1..4.json): opening relieves compression at every node, no non-positive
  diagonal or 2x2 principal minor -> the end nodes are not ill-posed by themselves.
- Slope Case1 (diag-c5b-*, diag-c5c-*): stops at F 0.581126 (74/147 sliding); node 144 cracks; gradual cohesion release
  stalls at factor 0.869; forcing it open gives penetration -> suspected non-existence of the coupled friction/opening
  solution at that state. DIAGNOSTIC.

## Not resolved (DIAGNOSTIC values)
- planar Case4 c,phi: tension cut-off stops at 2.917151 (Newton cycling; LE 3.055901, -4.54%); cohesive zone gc=1e-3 m
  reaches 2.934140 then the root unloads (at peak 70 sliding + 9 open / 87, not a mechanism). Debond variants stall at
  2.76937; Case1 debond 0.97052. c2e-follow2-run1, c2f-cohesive-zone-run2-cz, -run3-cz-guard.
- slopes Case1-4 (refined lines): c3-slopes-f2-case*.json (plain cut-off; all FAILED early: 0.2236 NaN-fixed later,
  1.0777, 0.7016, 2.0015) and c3-slopes-f2cz-case*.json (gc 1e-3, mu 1e-6,1e-8: Case1 PEAK 0.645537 not a mechanism,
  Case2 FAILED 1.294912 with 100+14/120, Case3 FAILED 0.729301, Case4 spurious branch F->0). V6 UNDETERMINED (1e-7 and 1e-5).
- Not produced: tolerance-sensitivity table (needs whole-surface F), candidate re-selection, V5/V6 re-judgement.
  k0/ directory absent at 05:15 JST.

## Figures
figs/c2-planar-F-slip.png, figs/c3-slopes-F-slip.png (copies in figs_report_20261206/). make_figs_c.py.

## Reproduce
```
cd <repo>; source .venv/bin/activate; export PYTHONPATH=$PWD/source/elastic_bem_unified OPENBLAS_NUM_THREADS=4
cd validation/slip_surface_dd/2026-12-06
python run_c2_verify_opening.py c2-verify-opening-recheckN.json
python run_c2e_follow2.py c2e-follow2-runN.json            # refuses existing names
C2F_CZ=1 [C2F_GUARD=1] [C2F_GAPW=0] python run_c2f_cohesive_zone.py c2f-...json
python run_c3_slopes.py --cases 0 --tag=-NAME [--gc 1e-3 --mu 1e-6,1e-8] [--debond]
python make_figs_c.py
```
superseded/ holds killed or wrong runs (kept as evidence). HANDOFF_20261206.md (repo root) has the step log.

## Session 5 (06:30-06:55 JST): no tension cut-off (main condition for comparison with FEM)
The reference FEM is computed without a tension cut-off, so the no-cut-off results are the main comparison; the
tension-cut-off results are listed only as a reference. eSPFEM's tension treatment is not known.
`OpeningInterface.follow2(..., tension=...)`: `"cutoff"` (default, unchanged), `"closed"` (the interface never opens,
slip only by Mohr-Coulomb friction + cohesion, strength c + tan(phi)<p>), `"mc_cap"` (Mohr-Coulomb with the tension
truncated at the apex c*cot(phi): closed while p >= -c cot(phi), strength c + tan(phi) p, an open node carries
-c cot(phi) and no shear). Also `pivot_march=(h0,hmin,hmax)` (after the arc-length Newton fails, march F upward by
active-set pivoting; no state even at F(1+hmin) -> status PIVOT_LIMIT). Default results re-checked unchanged:
c2e-follow2-run6-tensionopt (block 1.4000000031, c0 -5.7e-7), c4b-crack-run6-tensionopt (Case4 2.997135, Case1 1.050268).
Table: c7-tension-table.md / .json (make_table_c7.py); runs: run_c7_tension.py -> c7-tension-{planar,slope}-*.json.

- planar (rigid-wedge LE 1.090259 / 3.055901): mc_cap Case1 PLATEAU 1.090258 (-5.9e-7), Case4 PLATEAU 3.055899 (-7.3e-7);
  closed 1.091173 (+0.08 %) / 3.059910 (+0.13 %); 87/87 sliding, force residual 2.3e-7 (cut-off: 1.050268 / 2.997135).
- slopes, closed: no limit. F rises without bound with all nodes sliding (F > 800 at 0.6-0.8 m mean slip, tension up
  to 12 MPa, force residual up to 2e-4): a curved line cannot move as a rigid body without opening or penetration.
- slopes, mc_cap (DIAGNOSTIC, no mechanism): the arc-length Newton fails from step ~23-25 and active-set pivoting finds
  no state above F(1+1e-5) (PIVOT_LIMIT) with one node open at the apex and 23/147, 37/120, 3/264, 24/120 nodes
  still sticking. Case1 0.644863 (FEM 0.69 -6.5 %), Case2 1.185440 (-12.8 %), Case3 2.331606 (+94 %; c 20, phi 5:
  apex 229 kPa, 260/264 sliding, locked like "closed"), Case4 2.188559 (-4.0 %). Force residual at the stop
  6e-6 to 1.8e-5 (> 1e-7 gate, >= 1e-6). The run without pivot march stops at the step cap with nearly the same F.
- Therefore no whole-surface limit for the slopes in either no-cut-off form; tolerance table, candidate re-selection
  and V5/V6 not run (they need a whole-surface F).
- regression/test_tension.py (block equal in all three modes; stored planar values) + test_contact/test_search OK.
