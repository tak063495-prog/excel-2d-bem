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

    def __init__(self, points, edges, starts, ends, *, order=3):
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
        self.samples = a[:, None, :] + (1 + abscissa[None, :, None]) / 2 * delta[:, None, :]
        self.weights = self.lengths[:, None] * weights / 2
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

    def minimize(self, stress, cohesion, friction, *, direction=1):
        """Minimize integral of strength divided by signed driving shear.

        Friction is tan(phi). The normal points out of the body on the left
        of an oriented segment. Tensile stress contributes no friction.
        """
        stress = np.asarray(stress, dtype=float)
        expected = self.samples.shape[:2] + (2, 2)
        if (stress.shape != expected or not np.isfinite(stress).all() or
                not np.isfinite([cohesion, friction]).all() or
                cohesion <= 0 or friction < 0 or direction not in (-1, 1)):
            raise ValueError("Finite planar stress, positive cohesion and nonnegative friction required.")
        traction = np.einsum("eqij,ej->eqi", stress, self.normals)
        pressure = -np.einsum("eqi,ei->eq", traction, self.normals)
        shear = -direction * np.einsum("eqi,ei->eq", traction, self.tangents)
        resistance = np.sum(self.weights * (cohesion + friction * np.maximum(pressure, 0)), axis=1)
        driving = np.sum(self.weights * shear, axis=1)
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
                return SearchResult(nodes, strength, load, iteration)
            ratio = updated
        raise RuntimeError("Fractional shortest path did not converge.")
