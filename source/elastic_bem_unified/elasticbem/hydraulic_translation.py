"""Grouped scalar hydraulic M2L. Monopoles are invariant; dipoles rotate as vectors."""

import numpy as np
from scipy.linalg.interpolative import interp_decomp
from .seepage import _kernel


class HydraulicTranslations:
    def __init__(self, plan, ch, op, budget):
        d = op.d
        self.op, self.ch, self.budget = op, ch, budget
        self.cache = {}
        self.bytes = 0
        groups = {}
        layout = np.arange(ch.q).reshape((ch.p,) * d)
        for a, b in plan.far:
            offset = b.center - a.center
            axes = tuple(np.argsort(abs(offset), kind="stable"))
            canonical = offset[list(axes)]
            signs = tuple(np.where(canonical < 0, -1, 1))
            key = (a.half, b.half, tuple(abs(canonical)))
            groups.setdefault(key, {}).setdefault((axes, signs), []).append(
                (a.number, b.number)
            )
        self.groups = []
        for key, orientations in groups.items():
            entries = []
            for (axes, signs), pairs in orientations.items():
                grid = layout.transpose(axes)
                for axis, sign in enumerate(signs):
                    if sign < 0:
                        grid = np.flip(grid, axis)
                gather = grid.ravel()
                entries.append(
                    (
                        np.array(pairs).T,
                        gather,
                        np.argsort(gather),
                        np.r_[0, np.asarray(axes) + 1],
                        np.r_[1, signs],
                    )
                )
            self.groups.append((key, entries))

    def matrix(self, key, shift):
        cache_key = (shift, key)
        if cache_key in self.cache:
            return self.cache[cache_key]
        a, b, offset = key
        grid = self.ch.grid
        delta = offset + b * grid[None, :, :] - a * grid[:, None, :]
        r = np.linalg.norm(delta, axis=2)
        val, der = _kernel(self.op.d, r, self.op.length, shift)
        K = np.concatenate(
            (val[:, :, None], (der / r)[:, :, None] * delta), axis=2
        ).reshape(self.ch.q, -1)
        # Interpolate complete target rows, preserving all normal derivative columns.
        rank, index, proj = interp_decomp(np.ascontiguousarray(K.T), 1e-11, rand=False)
        factor = (K, None)
        if 0 < rank and rank * (K.shape[1] + K.shape[0]) < K.size // 2:
            basis = np.empty((K.shape[0], rank))
            basis[index[:rank]] = np.eye(rank)
            basis[index[rank:]] = proj.T
            rows = K[index[:rank]]
            if np.linalg.norm(K - basis @ rows) <= 1e-10 * np.linalg.norm(K):
                factor = (rows, basis)
        size = sum(x.nbytes for x in factor if x is not None)
        if self.bytes + size <= self.budget:
            self.cache[cache_key] = factor
            self.bytes += size
        return factor

    def apply(self, M, L, shift):
        for key, groups in self.groups:
            rows, basis = self.matrix(key, shift)
            for (targets, sources), gather, inverse, axes, sign in groups:
                for start in range(0, len(sources), 64):
                    sl = slice(start, start + 64)
                    values = M[sources[sl, None], gather[None, :]][:, :, axes] * sign
                    y = values.reshape(len(values), -1) @ rows.T
                    if basis is not None:
                        y = y @ basis.T
                    np.add.at(L, targets[sl], y[:, inverse])
