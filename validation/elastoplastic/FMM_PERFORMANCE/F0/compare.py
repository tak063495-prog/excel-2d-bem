"""Benchmark PR #14 against its frozen parent in independent processes."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np


def child(root, level, fraction, backend, directory):
    sys.path.insert(0, str(root / "source/elastic_bem_unified"))
    import scipy
    from threadpoolctl import threadpool_limits
    import verify_fmm_elastoplastic as fixture

    fixture.OUT = directory
    with threadpool_limits(limits=1):
        model = fixture.fixed_model(level, fraction)
        measurement, states, problem = fixture.execute(model, backend == "fmm")
    np.savez_compressed(directory / "history.npz",
                        boundary=np.array([s.boundary_unknown for s in states]),
                        stress=np.array([[p.stress for p in s.plastic_states] for s in states]),
                        plastic=np.array([[p.plastic_strain for p in s.plastic_states] for s in states]))
    (directory / "input.json").write_text(json.dumps(model, indent=2)+"\n")
    try:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_mib = peak/(1024**2 if sys.platform == "darwin" else 1024)
    except ImportError:
        import psutil
        peak_mib = psutil.Process().memory_info().peak_wset/1024**2
    measurement.update(peak_rss_mib=peak_mib, numpy=np.__version__, scipy=scipy.__version__,
                       local_derivative_bytes=(problem.np*problem.ne*8
                           if not hasattr(problem.actions, "_traction_layout")
                           else problem.m*problem.kp*problem.ke*8))
    (directory / "measurement.json").write_text(json.dumps(measurement, allow_nan=False)+"\n")


def relative(actual, reference, floor):
    # Compare every step and support, preserving the existing P7 floor.
    actual = np.asarray(actual)
    axes = (-2, -1) if actual.ndim == 4 else (-1,)
    return float(np.max(np.linalg.norm(actual-reference, axis=axes)
                        / np.maximum(floor, np.linalg.norm(reference, axis=axes))))


def git_sha(root):
    return subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()


def benchmark(baseline, candidate, output, levels, fraction):
    baseline_sha, candidate_sha = git_sha(baseline), git_sha(candidate)
    output.mkdir(parents=True, exist_ok=True)
    variants = {"baseline_fmm": (baseline, "fmm"), "candidate_fmm": (candidate, "fmm"),
                "baseline_dense": (baseline, "dense")}
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    rows, summaries, versions = [], [], {}
    digest_root = candidate / "source/elastic_bem_unified/elasticbem"
    hashes = {name: hashlib.sha256((digest_root/name).read_bytes()).hexdigest() for name in (
        "constant_source_action.py", "source_fmm.py", "model.py", "operators.py",
        "elastic_elimination.py", "elastoplastic.py", "fmm_elastoplastic.py")}
    for level in levels:
        for repeat in range(4):
            samples = {}
            with tempfile.TemporaryDirectory(dir=output) as scratch:
                # Rotate order to reduce drift while keeping each child cold.
                items = list(variants.items())
                for label, (root, backend) in items[repeat % 3:]+items[:repeat % 3]:
                    directory = Path(scratch)/label
                    directory.mkdir()
                    start = time.perf_counter()
                    subprocess.run([sys.executable, __file__, "--child", str(root), str(level),
                                    str(fraction), backend, str(directory)], env=env, check=True)
                    process_wall = time.perf_counter()-start
                    sample = json.loads((directory/"measurement.json").read_text())
                    with np.load(directory/"history.npz") as data:
                        fields = dict(data)
                    samples[label] = (sample, fields, process_wall)
                    if repeat == 0 and label == "baseline_dense":
                        (output/f"input_n{level}.json").write_text((directory/"input.json").read_text())
                reference = samples["baseline_dense"][1]
                for label, (sample, fields, process_wall) in samples.items():
                    errors = {name: relative(fields[name], reference[name], floor) for name, floor in
                              (("boundary", 1e-12), ("stress", 1.), ("plastic", 1e-12))}
                    if max(errors.values()) >= 1e-6:
                        raise AssertionError((level, repeat, label, errors))
                    versions = {key: sample[key] for key in ("numpy", "scipy")}
                    row = dict(level=level, repeat=repeat, warmup=repeat == 0, variant=label,
                               process_wall_seconds=process_wall, **errors)
                    for key in ("total_seconds", "setup_seconds", "solve_and_direct_certification_seconds",
                                "io_seconds", "peak_rss_mib", "boundary_dof", "plastic_points",
                                "plastic_unknowns", "actual_yielded_volume_fraction", "local_derivative_bytes"):
                        row[key] = sample[key]
                    row["boundary_far_blocks"] = sum(op["far_pairs"] for op in sample.get("boundary", []))
                    for kind in ("u", "strain"):
                        row[f"{kind}_far_pairs"] = sum(item[kind]["far_pairs"] for item in sample.get("sources", []))
                    rows.append(row)
                    print(level, repeat, label, f"{process_wall:.3f}s", flush=True)
            with (output/"raw_timings.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        stats = {}
        for label in variants:
            group = [row for row in rows if row["level"] == level and row["variant"] == label and not row["warmup"]]
            stats[label] = {key: dict(median=statistics.median(row[key] for row in group),
                                      min=min(row[key] for row in group), max=max(row[key] for row in group))
                            for key in ("process_wall_seconds", "setup_seconds", "peak_rss_mib")}
            stats[label]["max_history_error"] = max(row[name] for row in group
                                                    for name in ("boundary", "stress", "plastic"))
        summaries.append(dict(level=level, variants=stats))
    cpu = platform.processor()
    if not cpu and Path("/proc/cpuinfo").exists():
        cpu = next((row.split(":", 1)[1].strip() for row in Path("/proc/cpuinfo").read_text().splitlines()
                    if row.startswith("model name")), "")
    if (git_sha(baseline), git_sha(candidate)) != (baseline_sha, candidate_sha):
        raise RuntimeError("Benchmark revisions changed during measurement")
    report = dict(baseline_sha=baseline_sha, candidate_sha=candidate_sha, source_hashes=hashes,
                  platform=platform.platform(), cpu=cpu, python=platform.python_version(),
                  blas_threads=1, **versions, summaries=summaries)
    (output/"report.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        root, level, fraction, backend, directory = sys.argv[2:]
        child(Path(root), int(level), float(fraction), backend, Path(directory))
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("baseline", type=Path)
        parser.add_argument("candidate", type=Path)
        parser.add_argument("output", type=Path)
        parser.add_argument("--levels", type=int, nargs="+", default=[1, 2, 3])
        parser.add_argument("--fraction", type=float, default=1.)
        args = parser.parse_args()
        benchmark(args.baseline.resolve(), args.candidate.resolve(), args.output.resolve(),
                  args.levels, args.fraction)
