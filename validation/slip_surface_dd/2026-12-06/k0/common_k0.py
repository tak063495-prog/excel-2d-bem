"""K0 (at-rest earth pressure) initial-stress subtraction for the elastic-stress DP slip search.

2026-12-06, PR #22. Everything here is a *diagnostic* layered on the unchanged 2026-12-05b search
(run_b1_search.refine, common_b.FieldCache). No source/ file is modified; the default search is untouched.

Geostatic state removed from the gravity-only elastic BEM stress (compression negative):
    sigma_v = gamma * d,  sigma_h = K0 * sigma_v,  tau = 0,   K0 = nu / (1 - nu)
with the depth d defined by the variant:
    local : d = ground_y(x) - y   (depth below the ground surface directly above the point; level ground at the
                                   crest and toe, vertical overburden under the slope face)  -- spec "A"
    crest : d = 10 - y            (the in-situ state of the level ground at crest height, i.e. the state that
                                   existed before the slope was cut)                          -- spec "B"
Both are approximations: below a slope face the true initial stress depends on the construction/excavation
history and on the free surface; K0 is the lateral-restraint value of a level, laterally infinite deposit.

Two ways of using the subtracted field in R = int(c + tan(phi) max(sigma_n,0)) ds / int(tau) ds:
    full  : sigma' = sigma - sigma0 for both tau and sigma_n
    shear : tau from sigma - sigma0, sigma_n (friction) from the total sigma
"""
import json
import time
from pathlib import Path

import numpy as np

import sys

B_DIR = Path(__file__).resolve().parents[2] / "2026-12-05b"
sys.path.insert(0, str(B_DIR))
from common_b import FieldCache  # noqa: E402  (2026-12-05b helpers; its JSON writer is NOT used here)
from elasticbem.precision import json_safe  # noqa: E402
from elasticbem.slip_surface_dd import search as _search  # noqa: E402

ORIG_MINIMIZE = _search.SlipGraph.minimize
MODE = {"normal": None}  # when set (a stress callable), sigma_n comes from it instead of the passed stress


def minimize_split(self, stress, cohesion, friction, *, direction=1):
    """SlipGraph.minimize with the normal pressure taken from MODE['normal'] (same Dinkelbach DP).
    With MODE['normal'] None it is the original method."""
    normal_fn = MODE["normal"]
    if normal_fn is None:
        return ORIG_MINIMIZE(self, stress, cohesion, friction, direction=direction)
    stress = np.asarray(stress, float)
    total = np.asarray(normal_fn(self.samples.reshape(-1, 2)), float).reshape(stress.shape)
    expected = self.samples.shape[:2] + (2, 2)
    if (stress.shape != expected or not np.isfinite(stress).all() or cohesion <= 0 or friction < 0):
        raise ValueError("Finite planar stress, positive cohesion and nonnegative friction required.")
    normals = self.normals if self.sample_edge is None else self.normals[self.sample_edge]
    tangents = self.tangents if self.sample_edge is None else self.tangents[self.sample_edge]
    pressure = -np.einsum("eqij,ej,ei->eq", total, normals, normals)
    traction = np.einsum("eqij,ej->eqi", stress, normals)
    shear = -direction * np.einsum("eqi,ei->eq", traction, tangents)
    resistance = np.sum(self.weights * (cohesion + friction * np.maximum(pressure, 0)), axis=1)
    driving = np.sum(self.weights * shear, axis=1)
    if self.sample_edge is not None:
        resistance = np.bincount(self.sample_edge, resistance, minlength=len(self.edges))
        driving = np.bincount(self.sample_edge, driving, minlength=len(self.edges))
    _, path = self._path(-driving)
    if driving[path].sum() <= 0:
        raise ValueError("No path has positive net driving shear.")
    ratio = resistance[path].sum() / driving[path].sum()
    for iteration in range(1, 101):
        nodes, path = self._path(resistance - ratio * driving)
        load = float(driving[path].sum())
        strength = float(resistance[path].sum())
        if load <= 0:
            raise RuntimeError("Fractional search left its positive-driving domain.")
        updated = strength / load
        if abs(updated - ratio) <= 1e-12 * updated:
            return _search.SearchResult(nodes, strength, load, iteration)
        ratio = updated
    raise RuntimeError("Fractional shortest path did not converge.")


_search.SlipGraph.minimize = minimize_split


def geostatic(points, ground, gamma, k0, reference):
    """sigma0 (n,2,2), compression negative. reference 'local' or 'crest' (see module doc)."""
    points = np.asarray(points, float)
    ground = np.asarray(ground, float)
    top = np.interp(points[:, 0], ground[:, 0], ground[:, 1]) if reference == "local" else ground[:, 1].max()
    depth = np.maximum(top - points[:, 1], 0.)
    s = np.zeros((len(points), 2, 2))
    s[:, 0, 0], s[:, 1, 1] = -k0 * gamma * depth, -gamma * depth
    return s


class ShiftedCache:
    """FieldCache-compatible callable returning sigma - sigma0 (variant 'none' returns sigma)."""

    def __init__(self, raw, reference, ground, gamma, k0):
        self.raw, self.reference, self.ground, self.gamma, self.k0 = raw, reference, ground, gamma, k0

    def __call__(self, points):
        s = self.raw(points)
        if self.reference is None:
            return s
        return s - geostatic(points, self.ground, self.gamma, self.k0, self.reference)

    def report(self):
        return self.raw.report()


class PersistentFieldCache(FieldCache):
    """FieldCache with npz save/load (scratch outside the repo, resumable; not evidence)."""

    def save(self, path):
        keys = np.array(list(self.keys.keys()), float)
        order = np.array(list(self.keys.values()), int)
        np.savez(path, keys=keys, order=order, values=np.asarray(self.values))

    def load(self, path):
        data = np.load(path)
        self.values = list(data["values"])
        self.keys = {tuple(k): int(i) for k, i in zip(data["keys"], data["order"])}


def write_json(path, value):
    Path(path).write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")
