"""D4: chord refinement / force-residual sensitivity of the whole-surface limit on the selected (minimum-F) curve per
case, the tolerance rule (relax to 1e-5 only if the F difference between the 1e-5 level, the 1e-6 level and the best
residual is < 0.1 %), and V5 (re-selection by the redistributed whole-surface limit) / V6 (5 % reference band via
srm_acceptance.reference_comparison; PR16 gate assess_srm with only the evidence actually available).
F used: F at mechanism formation (first state with every node sliding), mc_cap (no tension cut-off: main condition).
Writes d4-tolerance-v5v6.{json,md}."""
import glob
import json
import os
import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parent), str(H.parents[1] / "2026-12-05")]
from d_common_post import mech  # noqa: E402
from elasticbem.srm_acceptance import assess_srm, reference_comparison  # noqa: E402
from run_v1 import MANIFEST, POLICY  # noqa: E402

INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]
SEL = {"Case1": ("b1-refined", "circle"), "Case2": ("b1-refined", "circle"), "Case3": ("k0-A-local-shear", "circle"),
       "Case4": ("b1-refined", "circle")}
CH = [(.25, "-pt1e-9"), (.125, "-ch0.125-pt1e-9"), (.0625, "-h0.25-e0.0625-ch0.0625-pt1e-9")]
out, L = {}, []
for i, (cid, (src, shape)) in enumerate(SEL.items()):
    levels = []
    for h, tag in CH:
        p = H / f"d2-{cid}-{src}-{shape}-mc_cap{tag}.json"
        if not p.exists():
            continue
        d = json.loads(p.read_text())
        m = mech(d)
        if m:
            levels.append(dict(chord_m=h, file=p.name, **m))
    rich = None
    if len(levels) >= 2:
        a, b = levels[-2], levels[-1]
        rich = b["F_mech"] - (a["F_mech"] - b["F_mech"]) * (b["chord_m"] / (a["chord_m"] - b["chord_m"]))
    pick = lambda tau: next((l for l in levels if l["force_rel_mech"] <= tau), None)
    best = min(levels, key=lambda l: l["force_rel_mech"]) if levels else None
    l5, l6 = pick(1e-5), pick(1e-6)
    rule = dict(F_at_1e5=None if l5 is None else l5["F_mech"], F_at_1e6=None if l6 is None else l6["F_mech"],
                F_best=None if best is None else best["F_mech"], best_force_rel=None if best is None else best["force_rel_mech"])
    if l5 is not None and l6 is not None:
        diff = max(abs(l5["F_mech"] / l6["F_mech"] - 1), abs(l5["F_mech"] / best["F_mech"] - 1))
        rule.update(max_rel_diff=diff, relax_to_1e5=diff < 1e-3, reason="compared")
    else:
        rule.update(max_rel_diff=None, relax_to_1e5=False,
                    reason="1e-6 level not reached at the mechanism with any chord -> difference not verifiable -> not relaxed"
                    if l6 is None else "1e-5 level not reached")
    if rich is not None and best is not None:
        # estimate (both the F offset and the residual at the mechanism are proportional to the chord, see the
        # table): F(tau) ~ F_inf + (F_best - F_inf) * tau / residual_best
        est = lambda tau: rich + (best["F_mech"] - rich) * tau / best["force_rel_mech"]
        rule["estimated_F_at_1e5"], rule["estimated_F_at_1e6"] = est(1e-5), est(1e-6)
        rule["estimated_rel_diff_1e5_vs_1e6"] = est(1e-5) / est(1e-6) - 1
    case = POLICY["cases"][i]
    v6 = {}
    for name, F in (("tol_1e-5 (F at the coarsest chord with residual <= 1e-5)", rule["F_at_1e5"]),
                    ("strict 1e-7", None),  # no state at the mechanism meets 1e-7
                    ("chord->0 extrapolation (diagnostic)", rich)):
        comp = reference_comparison(F, case, POLICY) if F else None
        gate = assess_srm(cid, dict(Fs=F, tolerance_profile="strict", initial_strength_factor=INITIAL[i]), POLICY)
        v6[name] = dict(F=F, comparison=comp, in_5pct=None if comp is None else bool(comp["distance"] <= .05),
                        gate_status=gate["status"], gate_reasons=gate["reasons"])
    out[cid] = dict(selected=dict(source=src, shape=shape), levels=levels, richardson_F=rich, tolerance_rule=rule, v6=v6,
                    references=dict(espfem=case["espfem"], fem=case["fem"]))
    L.append(f"### {cid} (selected: {src} {shape}, mc_cap)")
    L.append("| chord m | nodes | F at mechanism | force residual at mechanism | min residual after | dF/dm (/m) | F max reached |")
    L.append("|---|---|---|---|---|---|---|")
    for l in levels:
        L.append(f"| {l['chord_m']} | {l['nodes']} | {l['F_mech']:.6f} | {l['force_rel_mech']:.2e} | {l['min_force_rel_after_mech']:.2e} | "
                 f"{(l['dF_dm_per_m'] or 0):.3f} | {l['F_max']:.6f} |")
    L.append(f"chord->0 (linear Richardson): {'-' if rich is None else format(rich, '.6f')}; tolerance rule: {rule}")
    for k, v in v6.items():
        c = v["comparison"]
        L.append(f"- V6 {k}: F={'-' if v['F'] is None else format(v['F'], '.6f')}, "
                 f"distance={'-' if c is None else format(c['distance'], '.4f')}, tier={'-' if c is None else c.get('tier')}, "
                 f"gate={v['gate_status']}")
    L.append("")
(H / "d4-tolerance-v5v6.json").write_text(json.dumps(out, indent=1, default=float))
(H / "d4-tolerance-v5v6.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
