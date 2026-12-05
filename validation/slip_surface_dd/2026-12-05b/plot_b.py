"""Figures for the 2026-12-05b evidence (PNG, matplotlib)."""
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from common_b import HERE, PRIOR  # noqa: E402
from run_v1 import MANIFEST, POLICY  # noqa: E402

RP = json.loads((PRIOR / "rpfem-reference/provenance.json").read_text())
OUT = HERE / "figs"
OUT.mkdir(exist_ok=True)
POLY = np.asarray(MANIFEST["vertices"] + [MANIFEST["vertices"][0]], float)


def load(name):
    """Prefer the composite-rule evidence (name-composite.json) when it exists."""
    stem = name[:-5]
    for cand in ((stem + "-composite.json",) if not stem.endswith("-composite") and not stem.startswith(("b1-slope-sweep", "b2", "b3", "b5")) else ()) + (name,):
        p = HERE / cand
        if p.exists():
            return json.loads(p.read_text())
    return None


def refs(ax, i, horizontal=True):
    case = MANIFEST["cases"][i]
    low, high = POLICY["cases"][i]["acceptance_range"]
    ax.axhspan(low, high, color="#d9f0d9", label="pre-fixed 5% band")
    ax.axhline(case["espfem"], color="g", ls="--", lw=1, label=f"eSPFEM {case['espfem']}")
    ax.axhline(case["fem"], color="b", ls=":", lw=1, label=f"FEM {case['fem']}")
    ax.axhspan(RP[i]["lower_fs"], RP[i]["upper_fs"], color="#f3d0d0", alpha=.7, label="RPFEM lower-upper")


def rp_edges(i):
    from run_b1_search import rpfem_top
    return rpfem_top(i)


def sweep():
    d = load("b1-slope-sweep.json")
    if not d:
        return
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for i, ax in enumerate(axes.flat):
        refs(ax, i)
        cid = MANIFEST["cases"][i]["id"]
        for grid, mk in zip((1., .5, .25), "o^s"):
            rows = [r for r in d["rows"] if r["id"] == cid and r["grid_m"] == grid]
            if rows:
                ax.plot([r["span_m"] for r in rows], [r["ratio"] for r in rows], marker=mk, label=f"grid {grid} m")
        ax.set_title(cid)
        ax.set_xlabel("max edge span = grid x reach (m)")
        ax.set_ylabel("elastic stress ratio R")
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "b1_reach_sweep.png", dpi=130)
    plt.close(fig)


def refine():
    d, f = load("b1-slope-refine.json"), load("b4-footing-refine.json")
    fig, axes = plt.subplots(1, 5, figsize=(20, 4.2))
    for i in range(4):
        ax = axes[i]
        cid = MANIFEST["cases"][i]["id"]
        if d and cid in d:
            refs(ax, i)
            lv = [r for r in d[cid] if r["level"] == 0 or not r.get("path_changed", True) or r["repeat"] == 3]
            lv = {r["level"]: r for r in d[cid]}
            xs = sorted(lv)
            ax.plot(xs, [lv[k]["ratio"] for k in xs], "o-", label="banded DP")
            ax.plot(xs, [lv[k]["dense_reintegrated_ratio"] for k in xs], "x--", label="dense re-integration")
        ax.set_title(cid)
        ax.set_xlabel("refinement level (0: 0.5 m reach 6)")
    axes[0].legend(fontsize=6)
    ax = axes[4]
    if f:
        for key, val in f["results"].items():
            lv = {r["level"]: r for r in val["levels"]}
            xs = sorted(lv)
            ax.plot(xs, [lv[k]["ratio"] for k in xs], "o-", label=f"BEM {key}")
        ax.axhline(2 + math.pi, color="k", ls="--", label="Prandtl 5.142")
        ax.set_title("strip footing q/c")
        ax.set_xlabel("level (0: 0.25 m grid)")
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "b1_refinement_levels.png", dpi=130)
    plt.close(fig)


def paths():
    s, d = load("b1-slope-sweep.json"), load("b1-slope-refine.json")
    if not s:
        return
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    for i, ax in enumerate(axes.flat):
        cid = MANIFEST["cases"][i]["id"]
        ax.plot(*POLY.T, "k-", lw=1)
        pts, w = rp_edges(i)
        ax.scatter(*pts.T, s=4 + 30 * w / w.max(), c="#6aa0d8", alpha=.6, label="RPFEM top-10% edge jumps")
        for grid, reach, style, lab in ((.5, 1, "r--", "V1 graph (0.5 m, reach 1)"), (.5, 6, "m-", "0.5 m, reach 6")):
            r = [r for r in s["rows"] if r["id"] == cid and r["grid_m"] == grid and r["reach_columns"] == reach]
            if r:
                ax.plot(*np.asarray(r[0]["line_m"]).T, style, lw=1.5, label=f"{lab}: {r[0]['ratio']:.4f}")
        if d and cid in d:
            last = d[cid][-1]
            ax.plot(*np.asarray(last["line_m"]).T, "k-", lw=1.2, label=f"refined {last['grid_m']} m: {last['ratio']:.4f}")
        ax.set_aspect("equal")
        ax.set_title(f"{cid} (eSPFEM {MANIFEST['cases'][i]['espfem']}, RPFEM {RP[i]['lower_fs']:.3f}-{RP[i]['upper_fs']:.3f})")
        ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT / "b1_slope_paths.png", dpi=130)
    plt.close(fig)


def footing():
    s, f = load("b4-footing-sweep.json"), load("b4-footing-refine.json")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    ax = axes[0]
    if s:
        rows = [r for r in s["rows"] if "ratio" in r and r["domain_half_width_m"] == 4]
        for mesh in sorted({r["mesh_spacing_m"] for r in rows}):
            for span in sorted({r["span_m"] for r in rows}):
                sel = sorted([r for r in rows if r["mesh_spacing_m"] == mesh and abs(r["span_m"] - span) < 1e-9],
                             key=lambda r: r["grid_m"])
                if len(sel) > 1:
                    ax.plot([r["grid_m"] for r in sel], [r["ratio"] for r in sel], "o-",
                            label=f"mesh {mesh}, span {span:g} m")
        ax.axhline(2 + math.pi, color="k", ls="--", label="Prandtl 5.142")
        ax.set_xscale("log", base=2)
        ax.set_xlabel("search grid (m)")
        ax.set_ylabel("q/c (elastic stress ratio)")
        ax.legend(fontsize=6)
        ax.set_title("footing: full-grid search (domain 4 m)")
    ax = axes[1]
    if f:
        hf = .5
        R = hf * math.sqrt(2)
        a = np.linspace(-135, -45, 50)
        pr = np.r_[[[-hf, 0], [0, -hf]], np.c_[hf + R * np.cos(np.radians(a)), R * np.sin(np.radians(a))], [[2 * hf, -hf], [3 * hf, 0]]]
        ax.plot(*pr.T, "k--", label="one-sided Prandtl")
        for key, val in f["results"].items():
            last = val["levels"][-1]
            ax.plot(*np.asarray(last["line_m"]).T, label=f"{key}: {last['ratio']:.4f}")
        ax.plot([-.5, .5], [0, 0], "r-", lw=4, label="footing B=1 m")
        ax.set_aspect("equal")
        ax.set_xlim(-1, 2)
        ax.legend(fontsize=7)
        ax.set_title("refined footing paths")
    fig.tight_layout()
    fig.savefig(OUT / "b4_footing.png", dpi=130)
    plt.close(fig)


def case3():
    d = load("b2-case3-ranges.json")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.plot(*POLY.T, "k-", lw=1)
    pts, w = rp_edges(2)
    ax.scatter(*pts.T, s=4 + 30 * w / w.max(), c="#6aa0d8", alpha=.6, label="RPFEM P03N top-10% edges")
    for r in d["rows"]:
        if r["id"] == "Case3":
            ax.plot(*np.asarray(r["line_m"]).T, lw=1.3,
                    label=f"{r['variant']['label']}: R={r['ratio']:.4f}, d={r['rpfem_weighted_distance_m']:.2f} m")
    ax.set_aspect("equal")
    ax.legend(fontsize=7, loc="lower left")
    ax.set_title("Case3: range/floor variants (0.5 m grid, reach 6)")
    fig.tight_layout()
    fig.savefig(OUT / "b2_case3_variants.png", dpi=130)
    plt.close(fig)


def contact():
    d = load("b3-contact-residual.json")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(8, 5))
    for i, cid in enumerate(m["id"] for m in MANIFEST["cases"]):
        rows = [r for r in d["rows"] if r["id"] == cid and not r["bonded"] and r["force_order"] == 32 and r["xtol"] == 1e-10]
        uni = sorted([r for r in rows if r["end_spacing_m"] is None], key=lambda r: r["panels"])
        gra = sorted([r for r in rows if r["end_spacing_m"] is not None], key=lambda r: r["panels"])
        line, = ax.loglog([r["panels"] for r in uni], [r["max_rel"] for r in uni], "o-", label=f"{cid} uniform")
        ax.loglog([r["panels"] for r in gra], [r["max_rel"] for r in gra], "s--", color=line.get_color(), label=f"{cid} end-graded")
    ax.axhline(1e-7, color="k", ls=":", label="gate 1e-7")
    ax.set_xlabel("total boundary panels (both regions)")
    ax.set_ylabel("max region force residual (relative)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "b3_contact_residual.png", dpi=130)
    plt.close(fig)


def v5():
    d = load("b5-v5-v6.json")
    if not d:
        return
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    for ax, r in zip(axes.flat, sorted(d["rows"], key=lambda r: r["id"])):
        i = int(r["id"][-1]) - 1
        ax.plot(*POLY.T, "k-", lw=1)
        pts, w = rp_edges(i)
        ax.scatter(*pts.T, s=4 + 30 * w / w.max(), c="#6aa0d8", alpha=.6, label="RPFEM top-10% edges")
        ax.plot(*np.asarray(r["elastic_line_m"]).T, "m-", label=f"elastic reach 6: {r['elastic_ratio']:.4f}")
        ax.plot(*np.asarray(r["v5"]["final_line_m"]).T, "k--", label=f"V5 {r['v5']['status']} (F={r['v5']['factor']:.3f})")
        ax.set_aspect("equal")
        ax.set_title(r["id"])
        ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT / "b5_v5_lines.png", dpi=130)
    plt.close(fig)


def whole_surface():
    tags = ("case1", "case2", "case3", "case3-floor3", "case4")
    rows = [(t, r) for t in tags for r in (load(f"b6-whole-surface-{t}.json") or {"rows": []})["rows"]]
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for t, r in rows:
        i = int(r["id"][-1]) - 1
        tr = sorted(r["trials"], key=lambda x: x["factor"])
        x = [q["factor"] / MANIFEST["cases"][i]["espfem"] for q in tr]
        y = [q["sliding_nodes"] / q["nodes"] if q["contact_converged"] else np.nan for q in tr]
        line, = ax.plot(x, y, "o-", label=f"{t}: R/eSPFEM={r['elastic_ratio'] / MANIFEST['cases'][i]['espfem']:.3f}")
        bad = [q["factor"] / MANIFEST["cases"][i]["espfem"] for q in tr if not q["contact_converged"]]
        ax.plot(bad, [1.02] * len(bad), "x", color=line.get_color())
    ax.axvline(1, color="g", ls="--", lw=1, label="F = eSPFEM")
    ax.set_xlabel("strength-reduction factor F / eSPFEM")
    ax.set_ylabel("sliding node fraction (converged trials); x = contact not converged")
    ax.set_title("Item 5b: fixed-cut contact continuation stalls before whole-surface sliding")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "b6_whole_surface_continuation.png", dpi=130)
    plt.close(fig)


def footing_convergence():
    f = load("b4-footing-refine.json")
    if not f:
        return
    fig, ax = plt.subplots(figsize=(8, 5))
    for key, val in f["results"].items():
        lv = {r["level"]: r for r in val["levels"]}
        xs = sorted(lv)
        g = [lv[k].get("grid_m") or .25 for k in xs]
        ax.plot(g, [lv[k]["ratio"] for k in xs], "o-", label=f"BEM {key} (search)")
        ax.plot(g, [lv[k]["dense_reintegrated_ratio"] for k in xs], "x:", label=f"BEM {key} (dense re-int.)")
    ax.axhline(2 + math.pi, color="k", ls="--", label="Prandtl 5.142")
    ax.set_xscale("log", base=2)
    ax.invert_xaxis()
    ax.set_xlabel("local search grid along the line (m)")
    ax.set_ylabel("q/c")
    ax.set_title("strip footing: local refinement x BEM mesh")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "b4_footing_convergence.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    for fn in (sweep, refine, paths, footing, case3, contact, v5, whole_surface, footing_convergence):
        try:
            fn()
        except Exception as error:  # keep other figures
            print(fn.__name__, "failed:", error)
