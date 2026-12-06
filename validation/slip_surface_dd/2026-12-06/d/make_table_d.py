"""D tables: per case x candidate source x shape: fit deviations, elastic R, DD whole-surface F (mc_cap main; closed /
cutoff reference when present), LE on the same curve (Spencer; Bishop simplified as reference; log-spiral UB with
phi_F), and differences to eSPFEM / FEM. Writes d-table.md / d-table.json. Values read from the JSONs."""
import glob
import json
import sys
import os
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path.insert(0, str(H))
from d_common_post import mech  # noqa: E402
d1 = {(r["case"], r["source"]): r for r in json.loads((H / "d1-fit-lines.json").read_text())["rows"]}
le_path = H / "d3-le-run2.json"
d3 = {(r["case"], r["source"]): r for r in json.loads(le_path.read_text())["rows"]}
REF = {"Case1": (0.68, 0.69), "Case2": (1.30, 1.36), "Case3": (1.18, 1.20), "Case4": (2.27, 2.28)}


def dd(case, source, shape, mode, tag=""):
    p = H / f"d2-{case}-{source}-{shape}-{mode}{tag}.json"
    return json.loads(p.read_text()) if p.exists() else None


rows = []
for (case, source), r in d1.items():
    for shape in ("circle", "logspiral"):
        f = r["fits"][shape]
        if f is None:
            continue
        le = d3[(case, source)]
        row = dict(case=case, source=source, shape=shape, dev_max_m=f["dev_orig_to_fit_max_m"], dev_mean_m=f["dev_orig_to_fit_mean_m"],
                   dtheta_deg=f["dtheta_deg"], R_elastic_fit=f["R_elastic"], R_elastic_original=r["original"]["R_elastic"],
                   spencer=(le.get(f"spencer_{shape}") or {}).get("F"),
                   bishop_ref=(le.get("bishop_circle_reference") or {}).get("F") if shape == "circle" else None,
                   ub_phiF_fit=(le.get("ub_logspiral_phiF_fitted_sweep") or {}).get("F") if shape == "logspiral" else None,
                   ub_phiF_min=(le.get("ub_logspiral_phiF_min_over_sweep") or {}).get("F") if shape == "logspiral" else None)
        for mode in ("mc_cap", "closed", "cutoff"):
            d = dd(case, source, shape, mode)
            if d is None:
                continue
            s = d["summary"]
            pm = mech(d) or {}
            row[mode] = dict(status=s["status"][:40], F_max=s.get("F_max"), mechanism=bool(pm),
                             F_mech=pm.get("F_mech"), m_mech_mm=pm.get("m_mech_mm"), force_rel_mech=pm.get("force_rel_mech"),
                             m_end_mm=s.get("mean_slip_m", 0) * 1e3,
                             rise_per_10mm=None if not pm.get("dF_dm_per_m") else pm["dF_dm_per_m"] * .01 / pm["F_mech"],
                             slide_open_n=f"{s['at_peak']['sliding']}/{s['at_peak']['open']}/{s['nodes']}",
                             force_rel=s["at_peak"]["max_force_rel"], path_s=d["timing"]["path_s"], build_s=d["timing"]["contact_build_s"])
        e, fm = REF[case]
        m = row.get("mc_cap")
        if m and m["F_mech"]:
            row["mc_cap_rel_espfem"], row["mc_cap_rel_fem"] = m["F_mech"] / e - 1, m["F_mech"] / fm - 1
            if row["spencer"]:
                row["mc_cap_rel_spencer"] = m["F_mech"] / row["spencer"] - 1
            if row.get("ub_phiF_fit"):
                row["mc_cap_rel_ub"] = m["F_mech"] / row["ub_phiF_fit"] - 1
        rows.append(row)
(H / "d-table.json").write_text(json.dumps(rows, indent=1))
fmt = lambda v, p=".4f": "-" if v is None else format(v, p)
L = ["chord 0.25 m, BEM 0.5 m; F = DD mc_cap F at mechanism formation (all nodes sliding); F max = largest F reached later (rises with slip, slope proportional to the chord); comparisons use F at mechanism.", "",
     "| case | candidate | shape | dev max/mean m | R elastic (orig -> fit) | DD mc_cap F max (status) | F at mechanism | rise /10 mm after | slide/open/n | force res. at mech. | Spencer | Bishop (ref) | UB phi_F | vs eSPFEM | vs FEM | DD vs Spencer | time s |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    m = r.get("mc_cap") or {}
    L.append(f"| {r['case']} | {r['source']} | {r['shape']} | {r['dev_max_m']:.3f}/{r['dev_mean_m']:.3f} | {r['R_elastic_original']:.4f} -> {r['R_elastic_fit']:.4f} | "
             f"{fmt(m.get('F_max'))} ({m.get('status', '-')}) | {fmt(m.get('F_mech'))} | {fmt(m.get('rise_per_10mm'), '.2%')} | {m.get('slide_open_n', '-')} | "
             f"{fmt(m.get('force_rel_mech'), '.1e')} | {fmt(r['spencer'])} | {fmt(r['bishop_ref'])} | {fmt(r.get('ub_phiF_fit'))} | "
             f"{fmt(r.get('mc_cap_rel_espfem'), '+.2%')} | {fmt(r.get('mc_cap_rel_fem'), '+.2%')} | {fmt(r.get('mc_cap_rel_spencer'), '+.2%')} | "
             f"{fmt(None if not m else m['build_s'] + m['path_s'], '.0f')} |")
(H / "d-table.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
