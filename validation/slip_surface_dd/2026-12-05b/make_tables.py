"""Write TABLES.md from the 2026-12-05b JSON outputs (numbers copied verbatim)."""
import json
import math

from common_b import HERE
from run_v1 import MANIFEST, POLICY

P = 2 + math.pi
out = []


def load(name):
    p = HERE / name
    return json.loads(p.read_text()) if p.exists() else None


def pct(x):
    return f"{100 * x:+.2f}%"


def band(i, r):
    lo, hi = POLICY["cases"][i]["acceptance_range"]
    return "in" if lo <= r <= hi else "out"


for name, title in (("b1-slope-sweep.json", "Item 1a: grid x reach, V1 3-point rule per edge"),
                    ("b1-slope-sweep-composite.json", "Item 1b: grid x reach, composite rule (sub-segments <= 0.5 m, graded at crest/toe)")):
    d = load(name)
    if not d:
        continue
    out += [f"## {title}", "", "| grid m | reach | span m | edges | " + " | ".join(
        f"{c['id']} R (dense) [vs eSPFEM, band]" for c in MANIFEST["cases"]) + " | stress s |",
        "|---|---|---|---|" + "---|" * 5]
    keys = sorted({(r["grid_m"], r["reach_columns"]) for r in d["rows"]}, key=lambda k: (-k[0], k[1]))
    for g, k in keys:
        rows = {r["id"]: r for r in d["rows"] if r["grid_m"] == g and r["reach_columns"] == k}
        cells = []
        for i, c in enumerate(MANIFEST["cases"]):
            r = rows[c["id"]]
            cells.append(f"{r['ratio']:.5f} ({r['dense_reintegrated_ratio']:.5f}) [{pct(r['rel_espfem'])}, {band(i, r['ratio'])}]")
        any_ = rows["Case1"]
        out.append(f"| {g} | {k} | {any_['span_m']:g} | {any_['edges']} | " + " | ".join(cells)
                   + f" | {any_['timing']['stress_eval_s_shared_by_4_cases']:.1f} |")
    out += ["", f"Elastic BEM solve: {d['elastic_solve_s'][0]:.1f} s; stress targets {d['stress']['evaluated_targets']}, "
            f"quadrature converged: {d['stress']['quadrature_converged']}.", ""]

d = load("b1-slope-refine-composite.json")
if d:
    out += ["## Local slip-line refinement (banded re-search), composite rule", "",
            "| case | level | grid m | band ±m | reach | repeat | edges | R (DP) | R dense | vs eSPFEM | vs FEM | 5% band | RPFEM dist m | wall s |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in MANIFEST["cases"]:
        for r in d.get(c["id"], []):
            wall = sum(r.get("timing", {}).values())
            out.append(f"| {c['id']} | {r['level']} | {r.get('grid_m') or 0.5} | {r.get('band_halfwidth_m', '-')} | "
                       f"{r.get('reach_columns', 6)} | {r['repeat']} | {r['edges']} | {r['ratio']:.6f} | "
                       f"{r['dense_reintegrated_ratio']:.6f} | {pct(r['rel_espfem'])} | {pct(r['rel_fem'])} | "
                       f"{'in' if r['in_5pct_band'] else 'out'} | {r['rpfem_weighted_distance_m']:.2f} | {wall:.0f} |")
    es = d.get("elastic_solve_s", [None])[0]
    out += ["", f"Elastic BEM solve (mesh 0.5 m): {es:.1f} s." if es else "", ""]

d = load("b4-footing-refine-composite.json")
if d:
    out += [f"## Item 4b: footing local refinement (domain {d['domain_half_width_m']} m), composite rule; Prandtl {P:.4f}", "",
            "| BEM mesh m | level | grid m | reach | repeat | edges | q/c (DP) | q/c dense | vs 5.142 | wall s |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for key, val in d["results"].items():
        for r in val["levels"]:
            wall = sum(r.get("timing", {}).values())
            out.append(f"| {key[5:]} | {r['level']} | {r.get('grid_m') or 0.25} | {r.get('reach_columns', 4)} | {r['repeat']} | "
                       f"{r['edges']} | {r['ratio']:.5f} | {r['dense_reintegrated_ratio']:.5f} | {pct(r['rel_prandtl'])} | {wall:.0f} |")
        out.append(f"| {key[5:]} | elastic solve {val.get('elastic_solve_s') or 0:.1f} s | | | | | | | | |")
    out.append("")

d = load("b4-footing-sweep-composite.json")
if d:
    out += ["## Item 4a: footing full-grid search (composite rule, sub-segments <= 0.125 m)", "",
            "| domain m | mesh m | grid m | reach | span m | edges | q/c | dense | vs 5.142 | wall s |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for r in d["rows"]:
        if "ratio" in r:
            out.append(f"| {r['domain_half_width_m']} | {r['mesh_spacing_m']} | {r['grid_m']} | {r['reach_columns']} | "
                       f"{r['span_m']:g} | {r['edges']} | {r['ratio']:.5f} | {r['dense_reintegrated_ratio']:.5f} | "
                       f"{pct(r['rel_prandtl'])} | {sum(r['timing'].values()):.0f} |")
    out.append("")

d = load("b2-case3-ranges.json")
if d:
    out += ["## Item 2: Case3 (and Case1) range / floor variants, 0.5 m grid, reach 6, composite rule", "",
            "| case | variant | R | vs eSPFEM | entry | exit | min y | at entry lim | at exit lim | on floor level | RPFEM dist m |",
            "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in d["rows"]:
        lim_in = "lower" if r["entry_at_lower"] else ("upper" if r["entry_at_upper"] else "-")
        lim_out = "lower" if r["exit_at_lower"] else ("upper" if r["exit_at_upper"] else "-")
        out.append(f"| {r['id']} | {r['variant']['label']} | {r['ratio']:.5f} | {pct(r['rel_espfem'])} | {r['entry_m']} | "
                   f"{r['exit_m']} | {r['min_y_m']} | {lim_in} | {lim_out} | {r['on_lowest_level']} | "
                   f"{r['rpfem_weighted_distance_m']:.2f} |")
    out += ["", "Elastic yield-excess fraction (0.5 m interior grid): " + json.dumps(d["elastic_yield_excess"]), ""]

d = load("b3-contact-residual.json")
if d:
    out += ["## Item 3: fixed-cut contact force residual (first V4 factor, V1 0.5 m line)", "",
            "Uncut single region (same BEM, gravity): " + ", ".join(
                f"h={u['spacing_m']} m: {u['rel']:.3e}" for u in d["uncut"]), "",
            "| case | F | h m | end m | iface m | order | xtol | bonded | panels | max rel | upper | lower | whole | sliding | operator s | solve s |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in d["rows"]:
        out.append(f"| {r['id']} | {r['factor']} | {r['spacing_m']} | {r['end_spacing_m']} | {r.get('interface_spacing_m')} | "
                   f"{r['force_order']} | {r['xtol']:g} | {r['bonded']} | {r['panels']} | {r['max_rel']:.3e} | "
                   f"{r['upper_rel']:.2e} | {r['lower_rel']:.2e} | {r['whole_rel']:.2e} | {r['sliding_nodes']} | "
                   f"{r['timing']['contact_operator_s']:.0f} | {r['timing']['contact_solve_s']:.1f} |")
    out.append("")

d = load("b5-v5-v6.json")
ref = load("b1-slope-refine-composite.json") or {}
if d:
    for r in d["rows"]:  # refined R from the composite refinement run when b5 did not find one
        i = int(r["id"][-1]) - 1
        if r.get("refined_elastic_ratio") is None and ref.get(r["id"]):
            r["refined_elastic_ratio"] = ref[r["id"]][-1]["ratio"]
            r["refined_in_5pct_band"] = band(i, r["refined_elastic_ratio"]) == "in"
    out += [f"## Item 5: V4/V5/V6 with the reach-6 search (contact panels {d['contact_spacing_m']} m, end {d['contact_end_spacing_m']} m)", "",
            "| case | elastic R | 5% band | refined R | refined band | V4 accepted | V4 first max force | V5 F | V5 status | steps | sliding | V5 max force | V5 new R | RPFEM dist elastic/V5 m | V6 | Fs |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(d["rows"], key=lambda r: r["id"]):
        nr = ", ".join("-" if x is None else f"{x:.5f}" for x in r["v5"]["new_ratios"])
        fr = ", ".join(f"{x:.2e}" for x in r["v5"]["max_force_rel"])
        rr = "-" if r["refined_elastic_ratio"] is None else f"{r['refined_elastic_ratio']:.5f}"
        out.append(f"| {r['id']} | {r['elastic_ratio']:.5f} | {'in' if r['in_5pct_band'] else 'out'} | {rr} | "
                   f"{r['refined_in_5pct_band']} | {len(r['v4']['accepted'])}/{len(r['v4']['path'])} | "
                   f"{r['v4']['first_trial_max_force_rel']:.2e} | {r['v5']['factor']:.4f} | {r['v5']['status']} | "
                   f"{r['v5']['steps']} | {r['v5']['sliding']} | {fr} | {nr} | "
                   f"{r['rpfem_distance_elastic_m']:.2f}/{r['v5']['rpfem_distance_final_m']:.2f} | {r['v6']['status']} | {r['v6']['Fs']} |")
    out += ["", "| case | elastic solve s | graph s | stress s | DP s | V4 contact s | V5 s |", "|---|---|---|---|---|---|---|"]
    for r in sorted(d["rows"], key=lambda r: r["id"]):
        t = r["timing"]
        out.append(f"| {r['id']} | {t['elastic_solve_s']:.1f} | {t['graph_build_s']:.1f} | {t['stress_eval_s']:.1f} | "
                   f"{t['dp_search_s']:.2f} | {t['v4_contact_s']:.0f} | {t['v5_s']:.0f} |")
    out.append("")


d = load("b2b-case3-decomp.json")
if d:
    out += [f"## Item 2b: Case3 driving-shear decomposition (elastic field vs level-ground geostatic K0={d['K0']:.4f})", "",
            "| cut | R (b2) | zone | length m | resist kN/m | drive kN/m | geostatic-K0 drive kN/m |", "|---|---|---|---|---|---|---|"]
    for r in d["rows"]:
        for z, v in r["zones"].items():
            out.append(f"| {r['variant']} | {r['b2_ratio']:.5f} | {z} | {v['elastic']['length']:.2f} | {v['elastic']['resist']:.1f} | "
                       f"{v['elastic']['drive']:.1f} | {v['geostatic_K0']['drive']:.1f} |")
        out.append(f"| {r['variant']} | crest share of drive {r['crest_share_of_drive']:.3f}; geostatic/elastic crest drive {r['crest_geostatic_share_of_crest_drive']:.3f} | | | | | |")
    out.append("")

rows6 = []
for tag in ("case1", "case2", "case3", "case3-floor3", "case4"):
    d6 = load(f"b6-whole-surface-{tag}.json")
    if d6:
        rows6 += [(tag, r) for r in d6["rows"]]
if rows6:
    out += ["## Item 5b: whole-surface continuation on the fixed V5 cut (run_b6_whole_surface.py)", "",
            "F is the strength-reduction factor (c/F, tan(phi)/F). F_stall = last converged contact trial before the first "
            "non-converged one (bracket after 5 bisections). It is NOT a confirmed whole-surface limit: at F_stall only part of "
            "the nodes slide and the failure is a solver stall. Acceptance gate unchanged (contact converged AND force <= 1e-7).", "",
            "| case / cut | elastic R | F_stall | bracket | F_stall/R | sliding at F_stall | max force at F_stall | trials accepted | vs eSPFEM | V6 |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for tag, r in rows6:
        ok = [t for t in r["trials"] if t["contact_converged"]]
        last = max(ok, key=lambda t: t["factor"]) if ok else None
        acc = sum(t["accepted"] for t in r["trials"])
        i = int(r["id"][-1]) - 1
        esp = MANIFEST["cases"][i]["espfem"]
        fs = r["whole_surface_limit_F"]
        br = "[" + ", ".join("-" if b is None else f"{b:.5f}" for b in r["bracket"]) + "]"
        out.append(f"| {r['id']} / {r.get('cut_source', 'b5')} | {r['elastic_ratio']:.5f} | {'-' if fs is None else f'{fs:.5f}'} | {br} | " +
                   ("-" if fs is None else format(fs / r["elastic_ratio"], ".3f")) + " | " +
                   f"{'-' if last is None else str(last['sliding_nodes']) + '/' + str(last['nodes'])} | "
                   f"{'-' if last is None else format(last['max_force_rel'], '.2e')} | {acc}/{len(r['trials'])} | "
                   f"{'-' if fs is None else pct(fs / esp - 1)} | {r['v6']['status']} |")
    out.append("")

# Timing summary (wall seconds on the box; see machine.txt)
mach = (HERE / "machine.txt").read_text().strip().splitlines()
out += ["## Timing summary (wall clock, this box)", "", "Machine: " + "; ".join(l.strip() for l in mach if l.strip()), "",
        "RPFEM reference (Excel/VBA+DLL, user PC): D07A ~1,534 s, D03N ~9,415 s per case (upper+lower bound).", ""]
if ref:
    out += ["| case | elastic BEM solve s | level-0 search s (graph+stress+DP) | refinement levels s (sum) | V4 contact s | V5 s | total s |",
            "|---|---|---|---|---|---|---|"]
    b5 = {r["id"]: r for r in (load("b5-v5-v6.json") or {"rows": []})["rows"]}
    es = (ref.get("elastic_solve_s") or [0])[0]
    for c in MANIFEST["cases"]:
        lv = ref.get(c["id"])
        if not lv:
            continue
        l0 = sum(lv[0].get("timing", {}).values())
        lr = sum(sum(r.get("timing", {}).values()) for r in lv[1:])
        t5 = b5.get(c["id"], {}).get("timing", {})
        v4, v5 = t5.get("v4_contact_s"), t5.get("v5_s")
        tot = es + l0 + lr + (v4 or 0) + (v5 or 0)
        f = lambda x: "-" if x is None else f"{x:.0f}"
        out.append(f"| {c['id']} | {es:.1f} | {l0:.0f} | {lr:.0f} | {f(v4)} | {f(v5)} | {tot:.0f} |")
    out += ["", "Level-0 stress evaluation is shared by the four cases (one stress cache per run); runs overlapped on 8 vCPU, so the values are upper bounds.", ""]

(HERE / "TABLES.md").write_text("# 2026-12-05b tables (generated by make_tables.py)\n\n" + "\n".join(out) + "\n")
print("\n".join(out))
