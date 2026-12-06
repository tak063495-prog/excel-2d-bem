"""T-9 (2026-12-06): evaluate one shared candidate geometry (f/f-candidates-all.json) for Case1-4 with ONE contact build
(the cut model depends only on the line; c, phi enter only the Coulomb law), DD follow2 as d/run_d2_dd.py
(arc-length control, first load step, branch guard, ds_max 2 mm, crack_on_cycle, restart_after_crack, pivot fallback,
mech_switch, tension mc_cap, elastic gravity initial state; no K0).
Usage: run_g_screen.py GID CHORD OUTDIR [CASES=Case1,Case2,Case3,Case4]
Env SPACING (.5), END_SPACING (.0625), GRADING (.5), PLATEAU_TOL (1e-9), MAX_STEPS (400), THREADS (1),
MECH_EXTRA (10): stop the path MECH_EXTRA accepted steps after mechanism formation (first step with all nodes sliding or
open) through follow2's callback (status MECH_STOP); the path up to that step is unchanged, so F_mech is identical to a
full run (checked on G144 Case1/Case3 and G177 Case1-4). MECH_EXTRA<0 = full run.
PRUNE_F ("Case1:0.89,Case2:1.72,...", optional): before mechanism formation, stop when F exceeds the case threshold
(status PRUNED; the last F is kept as a lower indicator of F_mech; the threshold is 1.3 x the lowest F_mech already found
in the screening for that case, so the same rule for all cases). WALL_CAP (s, optional): stop a case path after this wall
time (status TIME_CAP, last F kept). Neither changes F_mech of a path that reaches mechanism before the stop.
Writes OUTDIR/g-GID-chCHORD-hSP-CASE.json per case; skips existing outputs (never overwrites)."""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "f"), os.path.join(HERE, "..")]
import numpy as np  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402

from common_d import write_json  # noqa: E402
from d_common_post import mech  # noqa: E402
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb  # noqa: E402
from elasticbem.slip_surface_dd.geometry import cut_model  # noqa: E402
from elasticbem.slip_surface_dd.opening import OpeningInterface  # noqa: E402
from make_candidates_all import line_of  # noqa: E402
from run_c2_verify_opening import MATERIAL, CONDITIONS, record, summary  # noqa: E402
from run_v1 import MANIFEST  # noqa: E402


def main(gid, chord, outdir, cases=("Case1", "Case2", "Case3", "Case4")):
    SP, ESP = float(os.environ.get("SPACING", ".5")), float(os.environ.get("END_SPACING", ".0625"))
    GR = float(os.environ.get("GRADING", ".5"))
    PT = float(os.environ.get("PLATEAU_TOL", "1e-9"))
    MS = int(os.environ.get("MAX_STEPS", "400"))
    chord = float(chord)
    outs = {c: os.path.join(outdir, f"g-{gid}-ch{chord:g}-h{SP:g}-{c}.json") for c in cases}
    todo = [c for c in cases if not os.path.exists(outs[c])]
    if not todo:
        return
    cand = json.load(open(os.path.join(HERE, "..", "f", "f-candidates-all.json")))
    geo = next(g for g in cand["geometries"] if g["gid"] == gid)
    line = line_of(geo, chord)
    import hashlib
    import elasticbem.slip_surface_dd.opening as _opm
    code_sha = hashlib.sha256(open(_opm.__file__, "rb").read()).hexdigest()
    with threadpool_limits(limits=int(os.environ.get("THREADS", "1"))):
        t0 = time.time()
        closed = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, SP, end_spacing=ESP, grading=GR))
        build = time.time() - t0
        for cid in todo:
            case = next(c for c in MANIFEST["cases"] if c["id"] == cid)
            law = Coulomb(case["c"], math.tan(math.radians(case["phi_deg"])))
            t1 = time.time()
            status, recs, fails, events = "ERROR", [], {}, []
            extra = int(os.environ.get("MECH_EXTRA", "10"))
            got, k_m = [], [None]

            class _Stop(Exception):
                pass

            thr = dict((kv.split(":")[0], float(kv.split(":")[1])) for kv in os.environ.get("PRUNE_F", "").split(",") if kv).get(cid)
            wall = float(os.environ["WALL_CAP"]) if os.environ.get("WALL_CAP") else None
            why = [None]

            def cb(rec):
                got.append(rec)
                if k_m[0] is None and rec["sliding_nodes"] + rec["open_nodes"] < rec["nodes"]:
                    if thr is not None and rec["F"] > thr:
                        why[0] = f"PRUNED(F>{thr:g})"
                        raise _Stop
                    if wall is not None and time.time() - t1 > wall:
                        why[0] = f"TIME_CAP({wall:g}s)"
                        raise _Stop
                if extra >= 0:
                    if k_m[0] is None and rec["sliding_nodes"] + rec["open_nodes"] == rec["nodes"]:
                        k_m[0] = len(got) - 1
                    if k_m[0] is not None and len(got) - 1 - k_m[0] >= extra:
                        raise _Stop
            try:
                op = OpeningInterface(closed)
                try:
                    steps, status = op.follow2(law, control="arclength", tension="mc_cap", first_load=True, branch_guard=True,
                                           ds_max=.002, crack_on_cycle=True, restart_after_crack=True, pivot_fallback=True,
                                           pivot_march=None, mech_switch=True, plateau_tol=PT, max_steps=MS, callback=cb)
                except _Stop:
                    steps, status = got, (why[0] or f"MECH_STOP(+{extra})")
                recs = [record(closed, s) for s in steps]
                for f in op.failures:
                    fails[f["reason"][:40]] = fails.get(f["reason"][:40], 0) + 1
                events = op.events
            except Exception as exc:  # keep a record of the failure; the candidate stays in the table as failed
                status = f"ERROR {type(exc).__name__}: {exc}"
            path_s = time.time() - t1
            s = summary(recs, status) if recs else dict(status=status)
            m = mech(dict(steps=recs)) if recs else None
            write_json(outs[cid], dict(t9=True, gid=gid, id=geo["id"], source=geo["source"], kind=geo["kind"], case=cid,
                                       c=case["c"], phi_deg=case["phi_deg"], chord_m=chord, spacing_m=SP, end_spacing_m=ESP,
                                       grading=GR, plateau_tol=PT, mech_extra=extra, prune_F=thr, wall_cap_s=wall, opening_sha256=code_sha, max_steps=MS, tension="mc_cap", control="arclength",
                                       line_m=line, min_y_m=float(line[:, 1].min()), status=status, summary=s, mech=m,
                                       failure_counts=fails, events=events,
                                       timing=dict(contact_build_s=build, path_s=path_s), steps=recs))
            print(f"{gid} ch{chord:g} {cid}: {status} F_mech={None if m is None else round(m['F_mech'], 5)} "
                  f"build={build:.0f}s path={path_s:.0f}s", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], tuple(a[3].split(",")) if len(a) > 3 else ("Case1", "Case2", "Case3", "Case4"))
