"""F - mean slip curves from the 2026-12-06 path-following JSONs (figs/*.png; copies to figs_report_20261206/)."""
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
FIG = HERE / "figs"
REPORT = HERE.parents[2] / "figs_report_20261206"
FIG.mkdir(exist_ok=True)
REPORT.mkdir(exist_ok=True)


def load(name):
    p = HERE / name
    return json.loads(p.read_text()) if p.exists() else None


def curve(ax, steps, label, **kw):
    ax.plot([s["mean_slip_m"] * 1e3 for s in steps], [s["F"] for s in steps], label=label, **kw)


out = []
e = load("c2e-follow2-run1.json")
f2 = load("c2f-cohesive-zone-run2-cz.json")
f3 = load("c2f-cohesive-zone-run3-cz-guard.json")
cr = load("c4b-crack-run2-peak15.json")
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
for ax, lab in zip(axes, ("c0_phi35", "Case1_c_phi", "Case4_c_phi")):
    ref = e[lab]["reference_F"]
    for r in e[lab]["runs"]:
        if r["control"] == "arclength" and not r["unknown_scale"]:
            curve(ax, r["steps"], f"arc-length cut-off{' +debond' if r['debond'] else ''} ({r['summary']['status'][:12]})")
    for src, tag in ((f2, "cz"), (f3, "cz+guard")):
        if src and lab in src:
            for r in src[lab]["runs"]:
                curve(ax, r["steps"], f"{tag} gc={r['gc_m']} ({r['summary']['status'][:12]})", ls="--")
    if cr and lab in cr:
        curve(ax, cr[lab]["steps"], f"cut-off + crack_on_cycle ({cr[lab]['summary']['status']} Fmax={cr[lab]['summary']['F_max']:.5f})", lw=2.2, color="k")
    ax.axhline(ref, color="k", lw=.8, ls=":", label=("exact" if lab.startswith("c0") else "rigid-wedge LE (upper ref.)") + f" {ref:.4f}")
    ax.set_title(f"planar cut {lab}")
    ax.set_xlabel("mean slip (mm)")
    ax.set_ylabel("F")
    ax.legend(fontsize=6)
fig.tight_layout()
p = FIG / "c2-planar-F-slip.png"
fig.savefig(p, dpi=130)
out.append(p)
fig, axes = plt.subplots(1, 4, figsize=(18, 4.5))
for k, ax in enumerate(axes):
    for tag, ls in (("f2", "-"), ("f2cz", "--")):
        d = load(f"c3-slopes-{tag}-case{k + 1}.json")
        if not d:
            continue
        for row in d["rows"]:
            s = row["summary"]
            curve(ax, row["steps"], f"{tag}: {s['status'][:20]} Fmax={s.get('F_max', 0):.4f}", ls=ls)
            ax.axhline(s["espfem"], color="k", lw=.8, ls=":", label=f"eSPFEM {s['espfem']}")
            ax.axhline(s["fem"], color="gray", lw=.8, ls="-.", label=f"FEM {s['fem']}")
    ax.set_title(f"slope Case{k + 1} (refined line) - DIAGNOSTIC")
    ax.set_xlabel("mean slip (mm)")
    ax.set_ylabel("F")
    ax.legend(fontsize=6)
fig.tight_layout()
p = FIG / "c3-slopes-F-slip.png"
fig.savefig(p, dpi=130)
out.append(p)
for p in out:
    shutil.copy2(p, REPORT / p.name)
    print(p, "->", REPORT / p.name)
