"""D figures: (1) per case, original candidate lines, fitted circles / log-spirals and the RPFEM upper-bound band
(top-decile jump edges of the witness); (2) F - mean slip of the DD runs (mc_cap main, closed / cutoff reference).
Writes figs/d-lines-overlay.png, figs/d-F-slip.png (copies to figs_report_20261206/)."""
import json
import os
import shutil
import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "2026-12-05b")]
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from run_b1_search import rpfem_top  # noqa: E402

FIG = H / "figs"
FIG.mkdir(exist_ok=True)
REPORT = H.parents[3] / "figs_report_20261206"
d1 = json.loads((H / "d1-fit-lines.json").read_text())["rows"]
SEL = json.loads((H / "d-selection.json").read_text()) if (H / "d-selection.json").exists() else {}
COL = {"b1-refined": "tab:blue", "k0-A-local-full": "tab:orange", "k0-A-local-shear": "tab:green"}
fig, axes = plt.subplots(2, 2, figsize=(15, 9))
for k, ax in enumerate(axes.flat):
    cid = f"Case{k + 1}"
    ax.plot([0, 10, 16, 20, 20, 0, 0], [10, 10, 4, 4, 0, 0, 10], "k-", lw=1)
    pts, w = rpfem_top(k)
    ax.scatter(pts[:, 0], pts[:, 1], s=6, c="m", alpha=.35, label="RPFEM upper-bound jumps (top 10%)")
    for r in (r for r in d1 if r["case"] == cid):
        L = np.asarray(r["original"]["line_m"])
        col = COL[r["source"]]
        ax.plot(L[:, 0], L[:, 1], color=col, lw=1, label=f"{r['source']} original")
        for shape, ls in (("circle", "--"), ("logspiral", ":")):
            f = r["fits"][shape]
            if f:
                P = np.asarray(f["line_m"])
                ax.plot(P[:, 0], P[:, 1], color=col, ls=ls, lw=1.6, label=f"{r['source']} {shape} (dev max {f['dev_orig_to_fit_max_m']:.2f} m)")
    s = SEL.get(cid)
    if s:
        P = np.asarray(s["line_m"])
        ax.plot(P[:, 0], P[:, 1], "r-", lw=2.5, alpha=.6, label=f"selected (min F): {s['source']} {s['shape']}")
    ax.set_aspect("equal")
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 11)
    ax.set_title(cid)
    ax.legend(fontsize=5.5, loc="lower left")
fig.tight_layout()
p1 = FIG / "d-lines-overlay.png"
fig.savefig(p1, dpi=130)
REF = {"Case1": (0.68, 0.69), "Case2": (1.30, 1.36), "Case3": (1.18, 1.20), "Case4": (2.27, 2.28)}
fig, axes = plt.subplots(1, 4, figsize=(20, 4.8))
for k, ax in enumerate(axes):
    cid = f"Case{k + 1}"
    for p in sorted(H.glob(f"d2-{cid}-*.json")):
        d = json.loads(p.read_text())
        st = d["steps"]
        tag = p.stem[len(f"d2-{cid}-"):]
        sel = SEL.get(cid) and tag.startswith(f"{SEL[cid]['source']}-{SEL[cid]['shape']}-")
        mode = d["tension"]
        style = dict(mc_cap=dict(lw=2 if sel else .7, alpha=1 if sel else .45), closed=dict(ls="--", lw=1.2), cutoff=dict(ls=":", lw=1.2))[mode]
        if mode != "mc_cap" and not sel:
            continue
        if "-pt" in tag and not sel:
            continue
        ax.plot([r["mean_slip_m"] * 1e3 for r in st], [r["F"] for r in st], label=tag if (sel or mode != "mc_cap") else None, **style)
    e, fm = REF[cid]
    ax.axhline(e, color="k", ls=":", lw=.8, label=f"eSPFEM {e}")
    ax.axhline(fm, color="gray", ls="-.", lw=.8, label=f"FEM {fm}")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, 300)
    ax.set_ylim(.5 * fm, 1.15 * fm)  # closed (dashed) leaves the frame: F rises without bound after the mechanism
    ax.set_xlabel("mean slip (mm)")
    ax.set_ylabel("F")
    ax.set_title(f"{cid}: DD on fitted curves (thin: all mc_cap candidates)", fontsize=9)
    ax.legend(fontsize=5.5)
fig.tight_layout()
p2 = FIG / "d-F-slip.png"
fig.savefig(p2, dpi=130)
for p in (p1, p2):
    shutil.copy2(p, REPORT / p.name)
    print(p, "->", REPORT / p.name)
