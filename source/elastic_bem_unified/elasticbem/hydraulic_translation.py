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
        self.uncached = set()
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
        orientations_seen = {}
        maps, inverses, signs_table = [], [], []
        for key, orientations in groups.items():
            pairs_list, orientation_ids = [], []
            for (axes, signs), pairs in orientations.items():
                orientation = (axes, signs)
                if orientation not in orientations_seen:
                    orientations_seen[orientation] = len(maps)
                    grid = layout.transpose(axes)
                    for axis, sign in enumerate(signs):
                        if sign < 0:
                            grid = np.flip(grid, axis)
                    gather = grid.ravel()
                    components = np.r_[0, np.asarray(axes) + 1]
                    maps.append((gather[:, None] * (d + 1) + components).ravel())
                    inverses.append(np.argsort(gather))
                    signs_table.append(np.r_[1, signs])
                pairs_list.append(np.asarray(pairs))
                orientation_ids.append(
                    np.full(len(pairs), orientations_seen[orientation], dtype=np.uint8)
                )
            targets, sources = np.concatenate(pairs_list).T
            self.groups.append((key, targets, sources, np.concatenate(orientation_ids)))
        self.maps, self.inverses, self.signs = map(
            np.asarray, (maps, inverses, signs_table)
        )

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
        if self.budget == 0 or cache_key in self.uncached:
            return K, None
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
        else:
            self.uncached.add(cache_key)
            return K, None
        return factor

    def apply(self, M, L, shift):
        moments = M.reshape(len(M), -1)
        for key, targets, sources, orientation in self.groups:
            rows, basis = self.matrix(key, shift)
            for start in range(0, len(sources), 64):
                sl = slice(start, start + 64)
                transform = orientation[sl]
                values = moments[sources[sl, None], self.maps[transform]].reshape(
                    -1, self.ch.q, self.op.d + 1
                )
                values *= self.signs[transform, None, :]
                y = values.reshape(len(values), -1) @ rows.T
                if basis is not None:
                    y = y @ basis.T
                np.add.at(
                    L,
                    targets[sl],
                    np.take_along_axis(y, self.inverses[transform], axis=1),
                )
