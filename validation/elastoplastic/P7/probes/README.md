# Intermediate evidence, not the final P7 gate

Only the named reports indexed by `../report.json` and `../RESULTS.md` decide
the phase. This directory preserves development attempts so their failures or
partial coverage are not hidden.

- `point_hierarchy*`: low p/loose theta failed the 1e-5 action target; higher
  accuracy configurations improved it. Far-only experiments exclude near data.
- `plastic_smoke*`, `plastic_tight*`, `plastic_tighter*`: full-field errors can
  hide isolated far-target errors. The final regression checks both and uses
  theta=.08 for polynomial fixtures, including degree2 in 3D.
- `performance_harness_failure*`: initial benchmark reference subclass used
  inherited analytic-check hooks without their bookkeeping. The test harness
  now aliases the direct P4 certification hooks; this was not a solver fix.
- `performance_candidate_partial*`: superseded nonisolated run, explicitly
  stopped after partial successful conditions. It is not a complete gate or
  a fair isolated RSS comparison. The final performance report uses new child
  processes, all 16 conditions, warmup and three repetitions.
- `source_actions_candidate*`, `source_actions_before*`,
  `source_actions_22_before_arrays*`: superseded successful subsets or reports
  before the final absolute-error/actual-reference NPZ evidence was saved.
- `coupling_candidate*`, `nonassociated_volume_candidate/`, `coupled*smoke*`:
  earlier experiments. Final 2D/3D coupling reports and accepted states are
  under `../coupling/`, executed after the numerical implementation freeze.

No failed accuracy setting is promoted by changing a tolerance. No partial or
smoke-only run is substituted for the final required suite.
