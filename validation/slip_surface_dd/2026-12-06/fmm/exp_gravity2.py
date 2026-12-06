"""Gravity load: dense boundary_rhs (cached reference npz) vs displacement-only GravityFMM, parameter sweep.
Usage: exp_gravity2.py GID CHORD SPACING "p:theta:leaf,..." """
import json, os, sys, time
import numpy as np
from common_fmm import model_for
from threadpoolctl import threadpool_limits
from elasticbem.model import build
from elasticbem.gravity import boundary_rhs
from elasticbem.slip_surface_dd.fmm_contact import gravity_rhs
gid, chord, sp, grid = sys.argv[1:5]
tag = f"{gid}-ch{float(chord):g}-h{float(sp):g}"
os.makedirs("gravity", exist_ok=True)
res = []
with threadpool_limits(1):
    regions, _, _ = build(model_for(gid, chord, sp))
    for k, r in enumerate(regions):
        ref_file = f"gravity/dense-{tag}-r{k}.npz"
        if os.path.exists(ref_file):
            z = np.load(ref_file); ref, td = z["ref"], float(z["seconds"])
        else:
            t = time.perf_counter(); ref, _ = boundary_rhs(r["mesh"], r["mat"]); td = time.perf_counter() - t
            np.savez(ref_file, ref=ref, seconds=td)
        for item in grid.split(","):
            p, th, leaf = item.split(":")
            t = time.perf_counter(); u, rep = gravity_rhs(r, p=int(p), theta=float(th), leaf=int(leaf)); tf = time.perf_counter() - t
            e = float(np.linalg.norm(u - ref) / np.linalg.norm(ref))
            res.append(dict(region=k, elements=r["mesh"].ne, nodes=len(r["mesh"].x), dense_s=td, p=int(p), theta=float(th), leaf=int(leaf), fmm_s=tf, rel_err=e,
                            near_pairs=rep.get("direct_near_pairs")))
            print(tag, k, r["mesh"].ne, f"dense {td:.1f}s p{p} th{th} leaf{leaf} {tf:.1f}s err {e:.2e} load {os.getloadavg()[0]:.1f}", flush=True)
json.dump(res, open(f"gravity/sweep-{tag}-{int(time.time())}.json", "w"), indent=1)
