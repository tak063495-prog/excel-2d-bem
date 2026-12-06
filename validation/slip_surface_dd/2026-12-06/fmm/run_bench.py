"""Speed sweep: run run_backend.py jobs (one isolated child process each, THREADS=1) with POOL concurrent workers.
jobs file lines: BACKEND P SPACING CHORD REP   (P applies to DD_BEM_FMM_P and DD_BEM_GRAV_P; '-' for dense)
Writes bench/repREP/*.json; skips jobs whose JSON exists; logs start/end, load average to bench/bench.log."""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
jobs_file, pool = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3
GID = os.environ.get("BENCH_GID", "G177"); CASES = os.environ.get("BENCH_CASES", "Case1")
log = open(os.path.join(HERE, "bench", "bench.log"), "a")


def tag(b, p, h, ch):
    t = f"{b}-{GID}-ch{float(ch):g}-h{float(h):g}"
    return t if b == "dense" else t + f"-fmmp{p}-gravp{p}"


def run(line):
    b, p, h, ch, rep = line.split()
    out = os.path.join(HERE, "bench", f"rep{rep}")
    if os.path.exists(os.path.join(out, tag(b, p, h, ch) + ".json")):
        return
    env = dict(os.environ, THREADS="1")
    if b != "dense":
        env.update(DD_BEM_FMM_P=p, DD_BEM_GRAV_P=p)
    t = time.time(); print(time.strftime("%H:%M:%S"), "start", line, "load", os.getloadavg()[0], file=log, flush=True)
    r = subprocess.run(["nice", "-n", "10", env["PY"], "-u", os.path.join(HERE, "run_backend.py"), b, GID, ch, h, out, CASES],
                       env=env, capture_output=True, text=True, cwd=HERE)
    print(time.strftime("%H:%M:%S"), "end", line, f"{time.time()-t:.0f}s rc={r.returncode}", r.stdout.strip()[-300:], r.stderr.strip()[-400:], file=log, flush=True)


lines = [l for l in open(jobs_file).read().splitlines() if l.strip() and not l.startswith("#")]
with ThreadPoolExecutor(pool) as ex:
    list(ex.map(run, lines))
