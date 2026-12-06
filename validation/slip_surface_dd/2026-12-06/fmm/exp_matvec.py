"""FMM boundary-operator matvec vs dense matvec on the cut-model regions: relative error and time per expansion order.
Usage: exp_matvec.py GID CHORD SPACING "4,6,8" [theta leaf]"""
import json, os, sys, time
import numpy as np
from common_fmm import model_for
from threadpoolctl import threadpool_limits
from elasticbem.model import build
from elasticbem.operators import FMM, Dense
from elasticbem.slip_surface_dd.fmm_contact import apply_many
gid, chord, sp, ps = sys.argv[1:5]
theta = float(sys.argv[5]) if len(sys.argv) > 5 else .35; leaf = int(sys.argv[6]) if len(sys.argv) > 6 else 24
tag = f"{gid}-ch{float(chord):g}-h{float(sp):g}"
os.makedirs("matvec", exist_ok=True); res = []
rng = np.random.default_rng(7)
with threadpool_limits(1):
    regions, _, _ = build(model_for(gid, chord, sp))
    for k, r in enumerate(regions):
        mesh, mat = r["mesh"], r["mat"]; n = len(mesh.x)
        t = time.perf_counter(); D = Dense(mesh, mat); td = time.perf_counter() - t
        T = rng.normal(size=(n, 2, 8)); U = rng.normal(size=(n, 2, 8))
        ref = apply_many(D, T, U)
        t = time.perf_counter(); [D.apply(T[:, :, 0], U[:, :, 0]) for _ in range(5)]; tdm = (time.perf_counter() - t) / 5
        for p in [int(v) for v in ps.split(",")]:
            t = time.perf_counter(); F = FMM(mesh, mat, p=p, leaf=leaf, theta=theta); tf = time.perf_counter() - t
            got = apply_many(F, T, U)
            err = float(np.linalg.norm(got - ref) / np.linalg.norm(ref))
            one = F.apply(T[:, :, 0], U[:, :, 0]); err1 = float(np.linalg.norm(one - ref[:, :, 0]) / np.linalg.norm(ref[:, :, 0]))
            t = time.perf_counter(); [F.apply(T[:, :, 0], U[:, :, 0]) for _ in range(3)]; tfm = (time.perf_counter() - t) / 3
            st = F.stats()
            res.append(dict(region=k, elements=mesh.ne, field_nodes=n, p=p, theta=theta, leaf=leaf, dense_assembly_s=td, dense_matvec_s=tdm,
                            fmm_setup_s=tf, fmm_matvec_s=tfm, rel_err_many=err, rel_err_single=err1, near_MB=st["near_matrix_MB"],
                            dense_MB=(D.Gmatrix.nbytes + D.Hmatrix.nbytes) / 2**20, far_pairs=st["far_pairs"], near_pairs=st["near_pairs"]))
            print(tag, k, n, f"p{p} err {err:.2e}/{err1:.2e} dense asm {td:.1f}s mv {tdm*1e3:.1f}ms | fmm setup {tf:.1f}s mv {tfm*1e3:.1f}ms near {st['near_matrix_MB']:.0f}MB dense {res[-1]['dense_MB']:.0f}MB", flush=True)
json.dump(res, open(f"matvec/matvec-{tag}-th{theta}-leaf{leaf}.json", "w"), indent=1)
