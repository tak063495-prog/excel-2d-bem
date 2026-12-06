"""One backend, one candidate, isolated process: contact build timing + follow2 (same options as g/run_g_screen.py)
for the given cases; saves bonded/response arrays (npz) and a JSON summary (F_mech per case, timings, peak RSS).
Usage: run_backend.py BACKEND GID CHORD SPACING OUTDIR [CASES]  (env as fmm_contact.py; THREADS=1)."""
import json, math, os, resource, sys, time
import numpy as np
from common_fmm import model_for, MANIFEST
from threadpoolctl import threadpool_limits
from d_common_post import mech
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.opening import OpeningInterface
from run_c2_verify_opening import record

backend, gid, chord, sp, outdir = sys.argv[1:6]
cases = sys.argv[6].split(",") if len(sys.argv) > 6 and sys.argv[6] else []
os.makedirs(outdir, exist_ok=True)
tag = f"{backend}-{gid}-ch{float(chord):g}-h{float(sp):g}"
for k in ("DD_BEM_FMM_P", "DD_BEM_FMM_THETA", "DD_BEM_GRAV_P", "DD_BEM_GRAV_THETA"):
    if os.environ.get(k):
        tag += f"-{k.split('_')[-2].lower()}{k.split('_')[-1].lower()}{os.environ[k]}"
out = dict(backend=backend, gid=gid, chord=float(chord), spacing=float(sp), env={k: v for k, v in os.environ.items() if k.startswith("DD_BEM")},
           load1_start=os.getloadavg()[0], cases={})
with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
    t0 = time.perf_counter()
    closed = ClosedInterface(model_for(gid, chord, sp), backend=backend)
    out["build_s"] = time.perf_counter() - t0
    out["n"] = closed.boundary.n; out["count"] = closed.count
    out["elements"] = [r["mesh"].ne for r in closed.regions]; out["field_nodes"] = [len(r["mesh"].x) for r in closed.regions]
    if backend != "dense":
        out["fast_report"] = closed.fast_report
    t = time.perf_counter(); op = OpeningInterface(closed); out["opening_init_s"] = time.perf_counter() - t
    np.savez_compressed(os.path.join(outdir, tag + ".npz"), bonded=closed.bonded, response=closed.response,
                        normal_response=op.normal_response, rhs=closed.rhs)
    for cid in cases:
        case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
        law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
        got, k_m = [], [None]

        class _Stop(Exception):
            pass

        def cb(rec):
            got.append(rec)
            if k_m[0] is None and rec["sliding_nodes"] + rec["open_nodes"] == rec["nodes"]:
                k_m[0] = len(got) - 1
            if k_m[0] is not None and len(got) - 1 - k_m[0] >= 10:
                raise _Stop
        t = time.perf_counter(); o = OpeningInterface(closed)
        try:
            steps, status = o.follow2(law, control="arclength", tension="mc_cap", first_load=True, branch_guard=True,
                                      ds_max=.002, crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True,
                                      pivot_march=None, mech_switch=True, plateau_tol=1e-9, max_steps=400, callback=cb)
        except _Stop:
            steps, status = got, "MECH_STOP(+10)"
        recs = [record(closed, s) for s in steps]
        m = mech(dict(steps=recs))
        out["cases"][cid] = dict(status=status, F_mech=None if m is None else m["F_mech"], steps=len(recs), path_s=time.perf_counter() - t,
                                 F_last=recs[-1]["F"] if recs else None)
    out["total_s"] = time.perf_counter() - t0
out["peak_rss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
out["load1_end"] = os.getloadavg()[0]
json.dump(out, open(os.path.join(outdir, tag + ".json"), "w"), indent=1, default=float)
print(json.dumps({k: out[k] for k in ("backend", "gid", "n", "build_s", "total_s", "peak_rss_MB")}), json.dumps(out["cases"]), json.dumps(out.get("fast_report", {}).get("timing", {})), flush=True)
