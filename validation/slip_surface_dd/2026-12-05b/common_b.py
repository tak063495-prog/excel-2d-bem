"""Shared helpers for the 2026-12-05b follow-up (search reach, contact residuals).

Prior evidence in ../2026-12-05 is read, never rewritten. Stress evaluation is
the unchanged direct interior evaluator, split over worker processes by target
chunks (each target is independent, so results are identical up to rounding
of the same arithmetic). Caches are keyed by the solved model and the targets.
"""
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "2026-12-05"
ROOT = HERE.parents[2]
sys.path.insert(0, str(PRIOR))
sys.path.insert(0, str(ROOT / "source/elastic_bem_unified"))

from elasticbem.precision import json_safe  # noqa: E402
from elasticbem.slip_surface_dd.stress import interior_stress  # noqa: E402

CONFIG_B = json.loads((HERE / "inputs.json").read_text())
WORKERS = int(os.environ.get("DD_WORKERS", "7"))
_STATE = {}


def write_json(name, value):
    (HERE / name).write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")


def _worker(args):
    chunk, options = args
    mesh, mat, u, t = _STATE["field"]
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    return interior_stress(chunk, mesh, mat, u, t, **options)


def parallel_stress(points, mesh, mat, u, t, **options):
    """interior_stress over process chunks; diagnostics merged conservatively."""
    points = np.asarray(points, float)
    if len(points) < 400 or WORKERS <= 1:
        return interior_stress(points, mesh, mat, u, t, **options)
    _STATE["field"] = (mesh, mat, np.asarray(u), np.asarray(t))
    pieces = np.array_split(points, max(WORKERS * 4, int(np.ceil(len(points) / 2000))))
    pieces = [p for p in pieces if len(p)]
    with ProcessPoolExecutor(WORKERS, mp_context=get_context("fork")) as pool:
        out = list(pool.map(_worker, [(p, options) for p in pieces]))
    stress = np.concatenate([o[0] for o in out])
    offsets = np.cumsum([0] + [len(p) for p in pieces])
    unconverged = sorted(int(i + off) for (s, c), off in zip(out, offsets) for i in c["unconverged_targets"])
    check = dict(out[0][1])
    check.update(quadrature_converged=all(c["quadrature_converged"] for _, c in out),
                 unconverged_targets=unconverged,
                 max_panel_sum_last_change_kPa=max(c["max_panel_sum_last_change_kPa"] for _, c in out),
                 parallel_chunks=len(pieces))
    return stress, check


def cached_stress(tag, points, region, u, t):
    """Direct stress at unique points with an on-disk cache (scratch, not evidence)."""
    points = np.asarray(points, float)
    key = hashlib.sha256(np.ascontiguousarray(points).tobytes() + np.asarray(u).tobytes()
                         + np.asarray(t).tobytes()).hexdigest()[:20]
    cache = HERE / "_cache"
    cache.mkdir(exist_ok=True)
    path = cache / f"{tag}-{key}.npz"
    if path.exists():
        data = np.load(path, allow_pickle=True)
        return data["stress"], json.loads(str(data["check"]))
    start = time.time()
    stress, check = parallel_stress(points, region["mesh"], region["mat"], u, t, check_inside=False)
    check = dict(check, wall_seconds=time.time() - start, target_count=len(points))
    np.savez(path, stress=stress, check=json.dumps(json_safe(check)))
    return stress, check


class FieldCache:
    """Per-point memo of direct interior stress for one solved region."""

    def __init__(self, region, u, t):
        self.region, self.u, self.t = region, np.asarray(u), np.asarray(t)
        self.keys, self.values = {}, []
        self.unconverged = 0
        self.evaluated = 0
        self.max_change = 0.
        self.seconds = 0.

    def __call__(self, points):
        points = np.asarray(points, float)
        keys = [tuple(k) for k in np.round(points, 10)]
        missing = [i for i, k in enumerate(keys) if k not in self.keys]
        if missing:
            start = time.time()
            uniq = {}
            for i in missing:
                uniq.setdefault(keys[i], i)
            idx = list(uniq.values())
            stress, check = parallel_stress(points[idx], self.region["mesh"], self.region["mat"],
                                            self.u, self.t, check_inside=False)
            self.unconverged += len(check["unconverged_targets"])
            self.max_change = max(self.max_change, check["max_panel_sum_last_change_kPa"])
            self.evaluated += len(idx)
            self.seconds += time.time() - start
            for j, i in enumerate(idx):
                self.keys[keys[i]] = len(self.values)
                self.values.append(stress[j, :2, :2])
        return np.asarray([self.values[self.keys[k]] for k in keys])

    def report(self):
        return dict(evaluated_targets=self.evaluated, unconverged_targets=self.unconverged,
                    quadrature_converged=self.unconverged == 0,
                    max_panel_sum_last_change_kPa=self.max_change, stress_wall_seconds=self.seconds)


def cached_graph_stress(graph, cache):
    return cache(graph.samples.reshape(-1, 2)).reshape(*graph.samples.shape[:2], 2, 2)


CORNERS = {"points": [[10., 10.], [16., 4.]]}  # slope crest and toe; footing scripts override


def dense_ratio(line, cache, cohesion, friction, step=0.05):
    """Re-integrate one polyline: composite 3-point Gauss, sub-segments <= step,
    shortened to half the distance to CORNERS["points"] (down to step/64)."""
    from elasticbem.slip_surface_dd.search import SlipGraph
    line = np.asarray(line, float)
    graph = SlipGraph(line, [(i, i + 1) for i in range(len(line) - 1)], [0], [len(line) - 1],
                      sample_spacing=step, singular_points=CORNERS["points"])
    return graph.minimize(cached_graph_stress(graph, cache), cohesion, friction).ratio


def graph_stress(graph, region, u, t, tag):
    samples, inverse = np.unique(graph.samples.reshape(-1, 2), axis=0, return_inverse=True)
    stress, check = cached_stress(tag, samples, region, u, t)
    return stress[inverse.ravel(), :2, :2].reshape(*graph.samples.shape[:2], 2, 2), check


def path_dense_ratio(line, region, u, t, cohesion, friction, step=0.05, tag="dense"):
    """Re-integrate one polyline with sub-segments <= step (3 Gauss points each)."""
    from elasticbem.slip_surface_dd.search import SlipGraph
    line = np.asarray(line, float)
    dense = [line[0]]
    for a, b in zip(line[:-1], line[1:]):
        k = max(1, int(np.ceil(np.linalg.norm(b - a) / step)))
        dense += [a + (b - a) * j / k for j in range(1, k + 1)]
    dense = np.asarray(dense)
    graph = SlipGraph(dense, [(i, i + 1) for i in range(len(dense) - 1)], [0], [len(dense) - 1])
    stress, _ = graph_stress(graph, region, u, t, tag)
    return graph.minimize(stress, cohesion, friction).ratio


def mean_distance(points, line):
    """Mean distance from points (n,2) to a polyline."""
    line = np.asarray(line, float)
    direction = np.diff(line, axis=0)
    offset = np.asarray(points)[:, None] - line[:-1]
    fraction = np.einsum("ijk,jk->ij", offset, direction) / np.sum(direction**2, axis=1)
    return np.linalg.norm(offset - np.clip(fraction, 0, 1)[..., None] * direction, axis=2).min(axis=1)
