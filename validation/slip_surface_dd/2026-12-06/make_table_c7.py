"""C7 comparison table: no tension cut-off (mc_cap = MC with tension truncated at c*cot(phi); closed = never opens)
vs tension cut-off (reference only). Writes c7-tension-table.{md,json}. Values read from the run JSONs."""
import json
from pathlib import Path

H = Path(__file__).resolve().parent
J = lambda n: json.loads((H / n).read_text()) if (H / n).exists() else None
rows = []
c4 = J("c4b-crack-run6-tensionopt.json")
LE = {"Case1": 1.090259, "Case4": 3.055901}
for cid in ("Case1", "Case4"):
    s = c4[f"{cid}_c_phi"]["summary"]
    rows.append(dict(geometry="planar", case=cid, condition="cut-off (reference)", status=s["status"], F=s["F_max"],
                     limit=s["mechanism"] and s["status"] in ("PLATEAU", "PEAK"), slide=s["at_peak"]["sliding"],
                     open=s["at_peak"]["open"], n=s["nodes"], force_rel=s["at_peak"]["max_force_rel"], path_s=None,
                     ref=dict(LE=LE[cid]), src="c4b-crack-run6-tensionopt.json"))
    for m in ("mc_cap", "closed"):
        d = J(f"c7-tension-planar-{cid}-{m}.json")
        s = d["summary"]
        rows.append(dict(geometry="planar", case=cid, condition=f"no cut-off {m}", status=s["status"], F=s["F_max"],
                         limit=s["limit_reached"], slide=s["at_peak"]["sliding"], open=s["at_peak"]["open"], n=s["nodes"],
                         force_rel=s["at_peak"]["max_force_rel"], path_s=d["timing"]["path_s"], ref=dict(LE=LE[cid]),
                         src=f"c7-tension-planar-{cid}-{m}.json"))
for k in range(1, 5):
    cid = f"Case{k}"
    c5 = J(f"diag-c5d-slope-case{k}-full.json")
    ref = None
    for m, name in (("mc_cap", f"c7-tension-slope-{cid}-mc_cap-pm.json"), ("mc_cap (no march)", f"c7-tension-slope-{cid}-mc_cap.json"),
                    ("closed", f"c7-tension-slope-{cid}-closed.json")):
        d = J(name)
        if not d:
            continue
        ref = d["references"]
        s = d["summary"]
        good = [r for r in d["steps"] if r["F"] < 1e3]
        rows.append(dict(geometry="slope", case=cid, condition=f"no cut-off {m}", status=s["status"][:60],
                         F=s["F_max"] if s["F_max"] < 1e3 else None, limit=s["limit_reached"],
                         slide=s["at_peak"]["sliding"], open=s["at_peak"]["open"], n=s["nodes"],
                         force_rel=s["at_peak"]["max_force_rel"], path_s=d["timing"]["path_s"], ref=ref, src=name,
                         note=None if s["F_max"] < 1e3 else f"no limit: F unbounded (last finite-looking F {good[-1]['F']:.3f} at mean slip {good[-1]['mean_slip_m'] * 1e3:.0f} mm), force residual up to {max(r['max_force_rel'] for r in d['steps']):.1e}"))
    if c5:
        kp = max(range(len(c5["path"])), key=lambda i: c5["path"][i]["F"])
        p = c5["path"][kp]
        rows.append(dict(geometry="slope", case=cid, condition="cut-off (reference)", status=c5["status"][:60], F=p["F"],
                         limit=False, slide=p["slide"], open=p["open"], n=c5["n"], force_rel=None, path_s=None, ref=ref,
                         src=f"diag-c5d-slope-case{k}-full.json"))
for r in rows:
    r["rel"] = {k: (None if r["F"] is None else r["F"] / v - 1) for k, v in (r["ref"] or {}).items()}
(H / "c7-tension-table.json").write_text(json.dumps(rows, indent=1, default=float))
L = ["| geometry | case | condition | status | F | limit? | slide/open/n at peak | force residual | path s | vs reference | note |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    rel = ", ".join(f"{k} {v:+.2%}" for k, v in r["rel"].items() if v is not None)
    L.append(f"| {r['geometry']} | {r['case']} | {r['condition']} | {r['status']} | "
             f"{'-' if r['F'] is None else format(r['F'], '.6f')} | {'yes' if r['limit'] else 'no (DIAGNOSTIC)'} | "
             f"{r['slide']}/{r['open']}/{r['n']} | {'-' if r['force_rel'] is None else format(r['force_rel'], '.1e')} | "
             f"{'-' if r['path_s'] is None else format(r['path_s'], '.0f')} | {rel} | {r.get('note') or ''} |")
(H / "c7-tension-table.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
