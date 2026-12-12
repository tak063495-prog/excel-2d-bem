"""Fractional shortest paths for signed shear on a directed acyclic graph."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class SearchResult:
    nodes: tuple[int, ...]
    resistance: float
    driving: float
    iterations: int

    @property
    def ratio(self):
        return self.resistance / self.driving


class SlipGraph:
    """A segment graph with nodes in topological order and Gauss stress samples.

    Incoming and outgoing endpoints are supplied by the caller. Intermediate
    negative shear is retained in the integral rather than counted as driving.
    """

    def __init__(self, points, edges, starts, ends, *, order=3, sample_spacing=None, singular_points=()):
        self.points = np.asarray(points, dtype=float)
        self.edges = np.asarray(edges, dtype=int)
        self.starts = frozenset(starts)
        self.ends = frozenset(ends)
        if (self.points.ndim != 2 or self.points.shape[1] != 2 or
                not np.isfinite(self.points).all() or not self.starts or not self.ends or
                self.starts & self.ends or not all(0 <= i < len(self.points) for i in self.starts | self.ends) or
                self.edges.ndim != 2 or self.edges.shape[1] != 2 or
                np.any(self.edges < 0) or np.any(self.edges >= len(self.points)) or
                np.any(self.edges[:, 0] >= self.edges[:, 1])):
            raise ValueError("A finite planar DAG with distinct endpoints is required.")
        a, b = self.points[self.edges].transpose(1, 0, 2)
        delta = b - a
        self.lengths = np.linalg.norm(delta, axis=1)
        if np.any(self.lengths == 0):
            raise ValueError("Zero-length slip segment.")
        self.tangents = delta / self.lengths[:, None]
        self.normals = self.tangents[:, [1, 0]] * [1, -1]
        abscissa, weights = np.polynomial.legendre.leggauss(order)
        self.sample_edge = None
        if sample_spacing is None:
            self.samples = a[:, None, :] + (1 + abscissa[None, :, None]) / 2 * delta[:, None, :]
            self.weights = self.lengths[:, None] * weights / 2
        else:
            # Composite Gauss rule: sub-segments no longer than sample_spacing.
            # Near a singular point (boundary corner) at distance r the local
            # sub-segment length is max(sample_spacing/64, r/2) (geometric
            # grading toward the closest point). Samples are stored flat as
            # (S, 1, 2) so callers can keep reshaping by samples.shape[:2].
            if not np.isfinite(sample_spacing) or sample_spacing <= 0:
                raise ValueError("Positive sample spacing required.")
            corners = np.asarray(singular_points, dtype=float).reshape(-1, 2)
            h, hmin = float(sample_spacing), float(sample_spacing) / 64
            breaks = []
            for k in range(len(self.edges)):
                length = self.lengths[k]
                uniform = np.linspace(0, 1, max(1, int(np.ceil(length / h - 1e-12))) + 1)
                if not len(corners):
                    breaks.append(uniform)
                    continue
                rel = corners - a[k]
                along = np.clip(rel @ self.tangents[k], 0, length)
                gap = np.linalg.norm(rel - along[:, None] * self.tangents[k], axis=1)
                nearest = int(np.argmin(gap))
                if gap[nearest] >= 2 * h:
                    breaks.append(uniform)
                    continue
                centre, d = along[nearest], gap[nearest]
                size = lambda x: min(h, max(hmin, np.hypot(d, x - centre) / 2))
                marks = [centre]
                while marks[-1] < length - 1e-12:
                    marks.append(min(length, marks[-1] + size(marks[-1])))
                left = [centre]
                while left[-1] > 1e-12:
                    left.append(max(0., left[-1] - size(left[-1])))
                marks = np.unique(np.r_[left, marks])
                breaks.append(marks / length)
            count = np.array([len(b) - 1 for b in breaks])
            edge = np.repeat(np.arange(len(self.edges)), count)
            lo = np.concatenate([b[:-1] for b in breaks])
            width = np.concatenate([np.diff(b) for b in breaks])
            t = lo[:, None] + (1 + abscissa[None, :]) / 2 * width[:, None]
            points_ = a[edge][:, None, :] + t[..., None] * delta[edge][:, None, :]
            self.sample_edge = np.repeat(edge, order)
            self.samples = points_.reshape(-1, 1, 2)
            self.weights = ((self.lengths[edge] * width)[:, None] * weights / 2).reshape(-1, 1)
        self.incoming = [[] for _ in self.points]
        for k, (left, right) in enumerate(self.edges):
            if left not in self.ends and right not in self.starts:
                self.incoming[right].append((int(left), k))

    def _path(self, cost):
        best = np.full(len(self.points), np.inf)
        parent = np.full(len(self.points), -1, dtype=int)
        best[list(self.starts)] = 0
        for node, incoming in enumerate(self.incoming):
            for left, edge in incoming:
                trial = best[left] + cost[edge]
                if trial < best[node]:
                    best[node] = trial
                    parent[node] = edge
        node = min(sorted(self.ends), key=best.__getitem__)
        if not np.isfinite(best[node]):
            raise ValueError("No path connects the specified endpoints.")
        nodes = [node]
        edges = []
        while parent[node] >= 0:
            edge = parent[node]
            edges.append(edge)
            node = int(self.edges[edge, 0])
            nodes.append(node)
        return tuple(reversed(nodes)), edges

    def _property(self, value, name):
        """Scalar, one value per original segment, or one per quadrature point."""
        data = np.asarray(value, dtype=float)
        if data.ndim == 0:
            data = np.broadcast_to(data, self.weights.shape)
        elif data.shape == (len(self.edges),):
            if self.sample_edge is not None:
                data = data[self.sample_edge]
            data = np.broadcast_to(data[:, None], self.weights.shape)
        if data.shape != self.weights.shape or not np.isfinite(data).all() or np.any(data < 0):
            raise ValueError(f"{name} must be finite and nonnegative at every sample.")
        return data

    def _integrals(self, stress, cohesion, friction, pore_pressure):
        stress = np.asarray(stress, dtype=float)
        expected = self.samples.shape[:2] + (2, 2)
        if stress.shape != expected or not np.isfinite(stress).all():
            raise ValueError("Finite planar stress required at every sample.")
        c = self._property(cohesion, "Cohesion")
        mu = self._property(friction, "Friction")
        water = self._property(pore_pressure, "Pore pressure")
        normals = self.normals if self.sample_edge is None else self.normals[self.sample_edge]
        tangents = self.tangents if self.sample_edge is None else self.tangents[self.sample_edge]
        traction = np.einsum("eqij,ej->eqi", stress, normals)
        pressure = -np.einsum("eqi,ei->eq", traction, normals) - water
        shear = -np.einsum("eqi,ei->eq", traction, tangents)
        resistance = np.sum(self.weights * (c + mu * np.maximum(pressure, 0)), axis=1)
        driving = np.sum(self.weights * shear, axis=1)
        if self.sample_edge is not None:
            resistance = np.bincount(self.sample_edge, resistance, minlength=len(self.edges))
            driving = np.bincount(self.sample_edge, driving, minlength=len(self.edges))
        if not np.isfinite(resistance).all() or not np.isfinite(driving).all():
            raise ValueError("Non-finite integrated slip force.")
        return resistance, driving

    def _minimum(self, resistance, driving):
        nodes, path = self._path(-driving)
        load = float(driving[path].sum())
        if load <= 0:
            return None
        accepted = SearchResult(nodes, float(resistance[path].sum()), load, 0)
        for iteration in range(1, 101):
            ratio = accepted.ratio
            if ratio == 0:
                return accepted
            nodes, path = self._path(resistance - ratio * driving)
            load = float(driving[path].sum())
            strength = float(resistance[path].sum())
            if load <= 0:
                # With nonnegative resistance this path cannot improve a positive
                # ratio. A zero-strength, zero-drive tie must not replace the witness.
                return accepted
            updated = strength / load
            if updated >= ratio:
                return SearchResult(accepted.nodes, accepted.resistance, accepted.driving, iteration)
            accepted = SearchResult(nodes, strength, load, iteration)
            if ratio - updated <= 1e-12 * updated:
                return accepted
        raise RuntimeError("Fractional shortest path did not converge.")

    def minimize(self, stress, cohesion, friction, *, direction=1, pore_pressure=0.):
        """Minimize integrated strength / signed driving shear for one direction.

        Friction is tan(phi). Use total stress with nonnegative pore pressure
        or effective stress with pore_pressure=0. Tension adds no friction.
        Material and water inputs may vary per segment or per Gauss point.
        """
        if direction not in (-1, 1):
            raise ValueError("Direction must be +1 or -1.")
        resistance, driving = self._integrals(stress, cohesion, friction, pore_pressure)
        result = self._minimum(resistance, direction * driving)
        if result is None:
            raise ValueError("No path has positive net driving shear.")
        return result

    def search_directions(self, stress, cohesion, friction, *, pore_pressure=0.):
        """Return each feasible shear direction and its best path, sharing quadrature.

        An empty dictionary means no connected path carries nonzero net shear.
        These candidates screen the supplied stress field, not an SRM collapse load.
        """
        resistance, driving = self._integrals(stress, cohesion, friction, pore_pressure)
        found = {}
        for sign in (1, -1):
            candidate = self._minimum(resistance, sign * driving)
            if candidate is not None:
                found[sign] = candidate
        return found
