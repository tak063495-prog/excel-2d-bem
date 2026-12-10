"""Gravity load vector: dense adaptive boundary_rhs vs existing GravityFMM, per region (time, relative error)."""
import sys, time, json
import numpy as np
from common_fmm import model_for
from threadpoolctl import threadpool_limits
from elasticbem.model import build
from elasticbem.gravity import boundary_rhs
from elasticbem.gravity_fmm import GravityFMM
gid, chord, sp = sys.argv[1:4]
ps = [int(v) for v in (sys.argv[4] if len(sys.argv) > 4 else "6,8").split(",")]
out = dict(gid=gid, chord=float(chord), spacing=float(sp), regions=[])
with threadpool_limits(1):
    regions, pairs, paired = build(model_for(gid, chord, sp))
    for r in regions:
        mesh, mat = r["mesh"], r["mat"]
        t = time.perf_counter(); ref, _ = boundary_rhs(mesh, mat); td = time.perf_counter() - t
        rec = dict(elements=mesh.ne, field_nodes=len(mesh.x), dense_s=td, fmm=[])
        for p in ps:
            for theta in (.35, .5):
                t = time.perf_counter(); g = GravityFMM(mesh, mat, mesh.x, p=p, leaf=16, theta=theta); u, _ = g.evaluate(); tf = time.perf_counter() - t
                err = float(np.linalg.norm(u - ref) / np.linalg.norm(ref))
                rec["fmm"].append(dict(p=p, theta=theta, s=tf, rel_err=err, max_abs=float(abs(u - ref).max())))
                print(gid, chord, sp, mesh.ne, f"dense {td:.1f}s", f"p{p} th{theta} {tf:.1f}s err {err:.2e}", flush=True)
        out["regions"].append(rec)
json.dump(out, open(f"exp-gravity-{gid}-ch{chord}-h{sp}.json", "w"), indent=1)
