"""T-9 pool driver (Windows/Linux): run_g_pool.py JOBS.txt OUTDIR NPROC; JOBS lines 'GID CHORD [CASES]'.
Each job runs in a fresh process (maxtasksperchild=1, spawn-safe). Existing outputs are skipped."""
import multiprocessing as mp
import os
import sys
import traceback


def work(job):
    gid, chord, cases, outdir = job
    try:
        import run_g_screen
        run_g_screen.main(gid, chord, outdir, cases)
        return f"OK {gid} {chord}"
    except Exception:
        return f"FAIL {gid} {chord}\n{traceback.format_exc()}"


if __name__ == "__main__":
    jobs_f, outdir, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(outdir, exist_ok=True)
    jobs = []
    for ln in open(jobs_f):
        p = ln.split()
        if p:
            jobs.append((p[0], p[1], tuple(p[2].split(",")) if len(p) > 2 else ("Case1", "Case2", "Case3", "Case4"), outdir))
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    with mp.get_context("spawn").Pool(nproc, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(work, jobs):
            print(r, flush=True)
    print("ALL DONE", flush=True)
