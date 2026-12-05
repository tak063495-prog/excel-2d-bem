"""Time identical full solves in fresh processes; alternating order, warmup excluded."""

import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["darcy2d", "darcy3d", "biot2d", "biot3d"])
    parser.add_argument("output", type=Path)
    parser.add_argument("sizes", type=int, nargs="+")
    parser.add_argument("--base", type=Path)
    parser.add_argument(
        "--single",
        action="store_true",
        help="One cold measurement per method, for exploratory model sizing.",
    )
    parser.add_argument(
        "--dense-first",
        action="store_true",
        help="Run Dense first for a single cold pair.",
    )
    parser.add_argument(
        "--biot-projection-mib",
        type=int,
        default=32,
        help="Projection budget for the current Biot FMM only.",
    )
    args = parser.parse_args()
    if args.biot_projection_mib <= 0 or (
        args.case != "biot3d" and args.biot_projection_mib != 32
    ):
        parser.error("--biot-projection-mib requires a positive Biot projection budget")

    if args.dense_first and not args.single:
        parser.error("--dense-first applies only to --single")

    here = Path(__file__).resolve().parent
    root = here.parents[3]
    impls = [("dense", root, "dense"), ("fmm", root, "fmm")]
    if args.base:
        impls.append(("previous_fmm", args.base.resolve(), "fmm"))
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "result.json"
        for n in args.sizes:
            for repeat in ([1] if args.single else range(4)):
                for label, repo, backend in (
                    impls if repeat % 2 == 0 or args.dense_first else impls[::-1]
                ):
                    env = dict(
                        os.environ,
                        OPENBLAS_NUM_THREADS="1",
                        OMP_NUM_THREADS="1",
                        MKL_NUM_THREADS="1",
                        PYTHONPATH=os.pathsep.join(
                            map(
                                str,
                                [
                                    repo / "source/elastic_bem_unified",
                                    repo / "validation/elastoplastic/P10_P18",
                                ],
                            )
                        ),
                    )
                    script = {
                        "darcy2d": here.parent / "solve.py",
                        "darcy3d": here / "darcy3d.py",
                        "biot2d": here / "mandel.py",
                        "biot3d": here / "cube.py",
                    }[args.case]
                    arguments = (
                        ["8", str(n), str(target), "0"]
                        if args.case == "biot3d"
                        else [str(n), str(target)]
                    )
                    if args.case == "biot3d" and label == "fmm":
                        arguments.append(str(args.biot_projection_mib))
                    start = time.perf_counter()
                    subprocess.run(
                        [sys.executable, str(script), backend, *arguments],
                        check=True,
                        env=env,
                    )
                    elapsed = time.perf_counter() - start
                    data = json.loads(target.read_text())
                    runs.append(
                        dict(
                            n=n,
                            repeat=repeat,
                            method=label,
                            wall_seconds=elapsed,
                            result=data,
                        )
                    )
                    print(n, repeat, label, round(elapsed, 3), flush=True)
    if args.case in ("darcy3d", "biot3d"):
        import numpy as np

        for row in runs:
            ref = next(
                r["result"]
                for r in runs
                if r["n"] == row["n"] and r["method"] == "dense"
            )
            result = row["result"]
            residual = result[
                "residual" if args.case == "darcy3d" else "boundary_residual"
            ]
            assert np.isfinite(residual) and residual <= 1e-8
            for field in (("head", "flux") if args.case == "darcy3d" else ("values",)):
                np.testing.assert_allclose(
                    result[field], ref[field], atol=1e-8, rtol=1e-6
                )
    summary = {}
    for n in args.sizes:
        selected = [row for row in runs if row["n"] == n and row["repeat"]]
        summary[n] = {
            name: statistics.median(
                row["wall_seconds"] for row in selected if row["method"] == name
            )
            for name, _, _ in impls
        }
    args.output.write_text(
        json.dumps(
            dict(
                case=args.case, single=args.single, medians_seconds=summary, runs=runs
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
