"""K0-subtraction slip-line search (T-7, 2026-12-06).

Runs the 2026-12-05b banded refinement (levels from 2026-12-05b/inputs.json, composite rule) on
   none      : unchanged elastic stress (reproduces b1-slope-refine-composite.json)
   local-full, local-shear, crest-full, crest-shear : see common_k0.py
for Case1-4, then re-evaluates every selected line with the original elastic stress and with the subtracted stress.
Output: k0-search.json (incremental). Scratch cache: /workspace/k0_scratch (not evidence).
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

import common_k0 as K  # noqa: E402 (puts 2026-12-05b on sys.path)
import run_b1_search as B
from common_b import CONFIG_B, dense_ratio
from elasticbem.slip_surface_dd.geometry import surface_graph
from run_b2b_case3_decomp import integrals, segments
from run_v1 import CONFIG, MANIFEST, slope_model

HERE = Path(__file__).resolve().parent
SCRATCH = Path("/workspace/k0_scratch")
VARIANTS = {"none": (None, "total"), "local-full": ("local", "full"), "local-shear": ("local", "shear"),
            "crest-full": ("crest", "full"), "crest-shear": ("crest", "shear")}
FLOOR_TOL = 0.07  # finest grid 0.0625 m: min_y <= this means the line runs on the lowest level y = 0


def indicators(line, raw, shifted_fn, c, tanphi, mat, ground, reference):
    """b2b-style zone split of the line (midpoint rule, sub-segments <= 0.1 m) with the raw elastic stress
    and with the subtracted stress; geostatic share for the reference."""
    mids, tang, lens = segments(np.asarray(line))
    s = raw(mids)
    out = dict(min_y_m=float(line[:, 1].min()), deepest_point_m=line[int(np.argmin(line[:, 1]))],
               on_floor=bool(line[:, 1].min() <= FLOOR_TOL), length_m=float(lens.sum()),
               length_below_y1_m=float(lens[mids[:, 1] < 1.].sum()), zones={})
    k0 = mat["nu"] / (1 - mat["nu"])
    geo = K.geostatic(mids, ground, mat["gamma"], k0, reference or "local")
    sh = shifted_fn(mids) if shifted_fn is not None else s
    zones = dict(all=np.ones(len(mids), bool), crest=mids[:, 0] < 10, slope=(mids[:, 0] >= 10) & (mids[:, 0] <= 16),
                 toe=mids[:, 0] > 16)
    for name, sel in zones.items():
        if sel.any():
            out["zones"][name] = dict(elastic=integrals(s[sel], tang[sel], lens[sel], c, tanphi),
                                      subtracted=integrals(sh[sel], tang[sel], lens[sel], c, tanphi),
                                      geostatic=integrals(geo[sel], tang[sel], lens[sel], c, tanphi))
    z = out["zones"]
    out["crest_drive_share_elastic"] = z["crest"]["elastic"]["drive"] / z["all"]["elastic"]["drive"] if "crest" in z else 0.
    out["crest_drive_share_subtracted"] = (z["crest"]["subtracted"]["drive"] / z["all"]["subtracted"]["drive"]
                                           if "crest" in z else 0.)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", default="local-full,none,crest-full,local-shear,crest-shear")
    ap.add_argument("--cases", default="Case3,Case1,Case2,Case4")
    ap.add_argument("--out", default="k0-search.json")
    args = ap.parse_args()
    B.COMPOSITE["on"] = True
    cfg = CONFIG_B["refine_slope"]
    mat = MANIFEST["material"]
    k0 = mat["nu"] / (1 - mat["nu"])
    ground = CONFIG["slope_ground_m"]
    raw = K.PersistentFieldCache(*B.solve(slope_model(CONFIG_B["slope_mesh_spacing_m"])))
    cache_file = SCRATCH / "field_cache.npz"
    if cache_file.exists():
        raw.load(cache_file)
        print(f"loaded {len(raw.values)} cached points", flush=True)
    g0 = surface_graph(ground, cfg["grid0_m"], CONFIG["entry_x_m"], CONFIG["exit_x_m"],
                       max_slope=CONFIG_B["max_path_slope"], reach=cfg["reach0"],
                       **B.sampling(cfg["grid0_m"], spacing=cfg["sample_spacing0_m"]))
    path = HERE / args.out
    results = json.loads(path.read_text()) if path.exists() else {}
    results.setdefault("meta", dict(
        K0=k0, gamma=mat["gamma"], nu=mat["nu"], ground=ground, floor_tol_m=FLOOR_TOL,
        elastic_solve_s=B.SOLVE_SECONDS, note="timings share one in-memory stress cache across variants/cases; "
        "seconds of later runs exclude stress already evaluated"))
    results.setdefault("runs", {})
    for case_id in args.cases.split(","):
        index = next(i for i, cs in enumerate(MANIFEST["cases"]) if cs["id"] == case_id)
        case = MANIFEST["cases"][index]
        c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
        for vname in args.variants.split(","):
            key = f"{vname}/{case_id}"
            if key in results["runs"] and results["runs"][key].get("done"):
                continue
            reference, usage = VARIANTS[vname]
            shifted = K.ShiftedCache(raw, reference, ground, mat["gamma"], k0)
            K.MODE["normal"] = raw if usage == "shear" else None
            start = time.time()
            ev0 = raw.seconds
            levels = B.refine(g0, ground, CONFIG["entry_x_m"], CONFIG["exit_x_m"], 0, cfg["levels"], shifted, c,
                              tanphi, CONFIG_B["max_path_slope"], f"{key}", None, sample_spacing=cfg["sample_spacing_m"])
            wall = time.time() - start
            final = levels[-1]
            line = np.asarray(final["line_m"])
            # evaluations of the selected line (dense, 0.05 m sub-segments, composite 3-point Gauss)
            K.MODE["normal"] = raw if usage == "shear" else None
            r_sel = dense_ratio(line, shifted, c, tanphi)  # selection definition, dense
            K.MODE["normal"] = None
            r_orig = dense_ratio(line, raw, c, tanphi)  # original elastic stress
            r_full = dense_ratio(line, K.ShiftedCache(raw, reference, ground, mat["gamma"], k0), c, tanphi) \
                if reference else r_orig
            ind = indicators(line, raw, shifted if reference else None, c, tanphi, mat, ground, reference)
            results["runs"][key] = dict(
                variant=vname, reference=reference, usage=usage, case=case_id, c=c, phi_deg=case["phi_deg"],
                espfem=case["espfem"], fem=case["fem"], levels=levels, final_ratio_dp=final["ratio"],
                final_ratio_selection_def_dense=r_sel, ratio_original_elastic_dense=r_orig,
                ratio_full_subtracted_dense=r_full,
                rel_espfem_original=r_orig / case["espfem"] - 1, rel_espfem_selection_def=r_sel / case["espfem"] - 1,
                rel_espfem_full_subtracted=r_full / case["espfem"] - 1,
                rpfem_weighted_distance_m=B.rpfem_distance(index, line), indicators=ind,
                wall_s=wall, stress_wall_s_in_run=raw.seconds - ev0, done=True)
            results["stress"] = raw.report()
            K.write_json(path, results)
            raw.save(cache_file)
            print(json.dumps(dict(key=key, R_dp=round(final["ratio"], 6), R_sel_dense=round(r_sel, 6),
                                  R_orig=round(r_orig, 6), R_full=round(r_full, 6), min_y=ind["min_y_m"],
                                  on_floor=ind["on_floor"], wall=round(wall))), flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
