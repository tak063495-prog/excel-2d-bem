"""Measure fixed 2D boundary actions with far interactions and a dense oracle."""
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time

import numpy as np


def sample(root, n, backend):
    sys.path.insert(0, str(root/"source/elastic_bem_unified"))
    from elasticbem import Dense, FMM, Material, Mesh
    from generate_examples import box_mesh
    from threadpoolctl import threadpool_limits

    with threadpool_limits(limits=1):
        vertices, elements, _ = box_mesh(2, n)
        mesh = Mesh(vertices, elements, 2, 2, dict(boundary_order=20, self_order=96))
        material = Material(dimension=2)
        rng = np.random.default_rng(723)
        u = rng.normal(size=mesh.x.shape)/material.E
        t = rng.normal(size=mesh.x.shape)
        start = time.perf_counter()
        op = Dense(mesh, material) if backend == "dense" else FMM(mesh, material, p=8, leaf=4, theta=.45)
        setup = time.perf_counter()-start
        values = op.apply(t, u)
        timings = []
        repeats = max(1, 320//n**2)
        for _ in range(7):
            start = time.perf_counter()
            for _ in range(repeats):
                op.apply(t, u)
            timings.append((time.perf_counter()-start)/repeats)
    return dict(dofs=mesh.x.size, setup_seconds=setup, samples=timings, values=values.tolist(),
                stats=op.stats(), far_interactions=0 if backend == "dense" else
                sum(len(a.ids)*len(b.ids) for a,b in op.far))


def compare(baseline, candidate, report):
    baseline_sha, candidate_sha = (subprocess.check_output(
        ["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
        for root in (baseline, candidate))
    rows = []
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for n in (8, 16, 32):
        values = {}
        for label, root, backend in (("dense", baseline, "dense"),
                                      ("baseline_fmm", baseline, "fmm"),
                                      ("candidate_fmm", candidate, "fmm")):
            data = subprocess.check_output([sys.executable, __file__, "--child", str(root),
                                            str(n), backend], text=True, env=env)
            values[label] = json.loads(data)
        exact = np.asarray(values["dense"]["values"])
        for label, row in values.items():
            field = np.asarray(row.pop("values"))
            row["median_matvec_seconds"] = statistics.median(row["samples"])
            row["relative_error"] = float(np.linalg.norm(field-exact)/np.linalg.norm(exact))
            assert row["relative_error"] <= 1e-6, (n, label, row["relative_error"])
            if label != "dense":
                assert 0 < row["far_interactions"] < (row["dofs"]//2)**2
        rows.append(dict(mesh_level=n, variants=values))
        print(n, {k: (v["median_matvec_seconds"],v["relative_error"]) for k,v in values.items()}, flush=True)
    report.write_text(json.dumps(dict(scope="2D boundary matvec only", p=8, leaf=4, theta=.45,
                                     baseline_sha=baseline_sha, candidate_sha=candidate_sha,
                                     numpy=np.__version__,
                                     blas_threads=1, rows=rows), indent=2)+"\n")


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        print(json.dumps(sample(Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4])))
    else:
        compare(*(Path(x).resolve() for x in sys.argv[1:]))
