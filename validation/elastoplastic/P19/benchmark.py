"""Measure complete fresh processes, including startup, mesh build, solve, queries and JSON I/O."""

import json, os, platform, sys, subprocess, tempfile, time
from pathlib import Path
import numpy as np
import scipy

if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        PYTHONPATH=str(here.parents[2] / "source/elastic_bem_unified"),
    )
    report = dict(
        platform=platform.platform(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        runs=[],
    )
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "run.json"
        for n in list(map(int, sys.argv[2:])) or [4, 12, 24]:
            for backend in ("fem", "dense", "fmm"):
                t = time.perf_counter()
                subprocess.run(
                    [
                        sys.executable,
                        str(here / "solve.py"),
                        backend,
                        str(n),
                        str(path),
                    ],
                    env=env,
                    check=True,
                )
                wall = time.perf_counter() - t
                row = json.loads(path.read_text())
                row["process_wall_seconds"] = wall
                report["runs"].append(row)
                print(n, backend, wall, flush=True)
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + "\n")
