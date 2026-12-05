"""Fixed geometric plan for repeated mixed-trace Biot boundary actions."""

import numpy as np
from scipy.sparse import bsr_matrix
from .biot_kernel import biot_batch
from .source_tree import SourceTargetPlan
from .tree import Chebyshev
from .rules import gauss01


def quadrature(mesh, e, x, index, order):
    if index is not None and index // mesh.nfield == e:
        at = mesh.param_nodes[index % mesh.nfield]
        if mesh.dimension == 2:
            g, w = gauss01(order)
            ext = np.array([-1 - at[0], 1 - at[0]])
            return (at[0] + ext[:, None] * g**3).reshape(-1, 1), (
                abs(ext[:, None]) * 3 * g**2 * w
            ).ravel()
        return mesh.integration_rule(e, x, self_param=at, order=order)
    return mesh.integration_rule(e, x, order=order)


def coefficients(kernel, offset):
    """Single layer and signed double-layer coefficients per source-normal axis."""
    d = kernel.dimension
    G, grad = biot_batch(kernel, offset)
    du = grad[..., :d, :]
    deriv = np.empty((*G.shape, d))
    deriv[..., :d, :] = kernel.shear * (du + du.swapaxes(-1, -2))
    hydro = (
        kernel.lame * np.trace(du, axis1=-2, axis2=-1)
        - kernel.alpha / kernel.dt * G[..., d]
    )
    deriv[..., :d, :] += hydro[..., None, None] * np.eye(d)
    deriv[..., d, :] = kernel.mobility * grad[..., d, :]
    return G, deriv


class BiotCollocation:
    def __init__(self, step, projection_mib=32):
        if type(projection_mib) is not int or projection_mib <= 0:
            raise ValueError("Biot projection budget must be a positive integer in MiB")
        mesh = step.mesh.recentered()
        self.kernel = k = step.kernel
        d = k.dimension
        n = d + 1
        bounds = mesh.v[:: mesh.nfield]
        source_centers = bounds.mean(axis=1)
        projection_budget = projection_mib * 1024**2
        self.translation_budget = max(projection_budget, 64 * 1024**2)
        plan = self.plan = SourceTargetPlan(mesh.x, source_centers, bounds, 4, 0.28)
        if d == 3 and mesh.order == 0:
            # Coarsen the leaves if the small-block representation would spill
            # into repeated full grid-to-grid translations during Krylov.
            def projected_bytes(tree):
                return sum(
                    8 * len(a.ids) * n * (len(b.ids) * 2 * n + 1) for a, b in tree.far
                )

            if projected_bytes(plan) > projection_budget:
                candidate = SourceTargetPlan(mesh.x, source_centers, bounds, 8, 0.28)
                if candidate.far and projected_bytes(candidate) <= projection_budget:
                    self.plan = plan = candidate
        self.ch = ch = Chebyshev(7 if d == 2 else 5, d)
        self.targets = []
        self.leaves = []
        self.up = []
        self.down = []
        self.groups = []
        self.cache = {}
        self.cache_bytes = 0
        param, w = mesh.regular_rule(step.order)

        def quad(e, s, w):
            y, j, norm = mesh.geometry(e, s)
            return y, norm, (w * j)[:, None] * mesh.shape(s)

        regular = [quad(e, param, w) for e in range(mesh.ne)]

        def source_basis(node):
            ids = np.concatenate(
                [np.arange(e * mesh.nfield, (e + 1) * mesh.nfield) for e in node.ids]
            )
            pack = []
            for e in node.ids:
                y, norm, W = regular[e]
                B = ch.basis(y - plan.origin, node.center, node.half)
                pack.append(
                    np.stack(
                        [B.T @ W] + [B.T @ (W * norm[:, j, None]) for j in range(d)],
                        axis=1,
                    )
                )
            return ids, np.concatenate(pack, axis=2)

        self.projected = []
        if plan.far:
            for node in plan.source_leaves:
                self.leaves.append((node.number, *source_basis(node)))
            for nodes, links in (
                (reversed(plan.source_nodes), self.up),
                (plan.target_nodes, self.down),
            ):
                for node in nodes:
                    for child in node.children:
                        B = ch.basis(
                            child.center - node.center + child.half * ch.grid,
                            np.zeros(d),
                            node.half,
                        )
                        links.append((node.number, child.number, B))
            for node in plan.target_leaves:
                self.targets.append(
                    (
                        node.number,
                        node.ids,
                        ch.basis(plan.targets[node.ids], node.center, node.half),
                    )
                )
            groups = {}
            for a, b in plan.far:
                groups.setdefault(plan.key(a, b), []).append((a, b))
            for key, pairs in groups.items():
                # For small clusters, contract the very same M2L with the
                # source moments and receiver basis once. Keep large blocks
                # hierarchical and cap the total packed storage.
                remaining = []
                K = None
                for a, b in pairs:
                    ns = len(b.ids) * mesh.nfield
                    nt = len(a.ids)
                    size = 8 * nt * n * (ns * 2 * n + 1)
                    if (
                        size > 8 * ch.q * ch.q * n**3 // 4
                        or self.cache_bytes + size > projection_budget
                    ):
                        remaining.append((a, b))
                        continue
                    ids, P = source_basis(b)
                    if nt < ch.q // 2:
                        # M2P: evaluate the source expansion at the physical
                        # receivers. Avoid expanding a handful of receivers
                        # onto an entire target grid.
                        delta = (plan.targets[a.ids] - b.center)[
                            :, None, :
                        ] - b.half * ch.grid
                        G, D = coefficients(k, delta)
                        kernel = np.concatenate(
                            (G, D.reshape(nt, ch.q, n, -1)), axis=-1
                        ).transpose(0, 2, 1, 3)
                    else:
                        if K is None:
                            K = self.translation(a, b)
                        B = ch.basis(plan.targets[a.ids], a.center, a.half)
                        kernel = (B @ K.reshape(ch.q, -1)).reshape(nt, n, ch.q, n * n)
                    single = np.einsum(
                        "taqb,qi->taib", kernel[:, :, :, :n], P[:, 0], optimize=True
                    )
                    double = np.einsum(
                        "taqbj,qji->taib",
                        kernel[:, :, :, n:].reshape(nt, n, ch.q, n, d),
                        P[:, 1:],
                        optimize=True,
                    )
                    norm = np.einsum(
                        "taqj,qj->ta", kernel[:, :, :, :d], P[:, 1:].sum(axis=2)
                    )
                    block = np.concatenate((single, double), axis=-1).reshape(
                        nt * n, -1
                    )
                    self.projected.append((a.ids, ids, block, norm))
                    self.cache_bytes += size
                if remaining:
                    self.groups.append(
                        (
                            key,
                            remaining[0],
                            np.array([a.number for a, b in remaining]),
                            np.array([b.number for a, b in remaining]),
                        )
                    )
        # Integrate the near blocks once, including the traction of a unit normal
        # load used by the pressure jump. Each block maps source [f,u] to u,p.
        rows = [[] for x in mesh.x]
        self.normal = np.zeros((len(mesh.x), n))
        near_panels = [[] for _ in mesh.x]
        for a, b in plan.near:
            for i in a.ids:
                near_panels[i].extend(b.ids)
        y, normals, weights = (np.array(parts) for parts in zip(*regular))
        for i, panels in enumerate(near_panels):
            x = mesh.x[i]
            panels = np.asarray(panels, dtype=int)
            gap = np.maximum(
                np.maximum(bounds[panels, 0] - x, x - bounds[panels, 1]), 0
            )
            safe = np.linalg.norm(gap, axis=1) > 0.2 * mesh.element_length[panels]
            regular_ids = panels[safe]
            chunk = max(1, 2048 // len(param))
            for start in range(0, len(regular_ids), chunk):
                ids = regular_ids[start : start + chunk]
                G, D = coefficients(k, x - y[ids])
                Dt = np.einsum("eqabj,eqj->eqab", D, normals[ids])
                blocks = np.einsum(
                    "eqi,eqab->eiab", weights[ids], np.concatenate((G, Dt), axis=-1)
                )
                rows[i].extend(zip(ids, blocks))
                self.normal[i] += np.einsum(
                    "eq,eqaj,eqj->a",
                    weights[ids].sum(axis=2),
                    G[:, :, :, :d],
                    normals[ids],
                )
            for e in panels[~safe]:
                s, w = quadrature(mesh, e, x, i, step.order)
                _, norm, W = quad(e, s, w)
                G, D = coefficients(k, -mesh.separation(e, s, x))
                Dt = np.einsum("qabj,qj->qab", D, norm)
                block = np.einsum("qi,qab->iab", W, np.concatenate((G, Dt), axis=2))
                self.normal[i] += np.einsum(
                    "q,qaj,qj->a", W.sum(axis=1), G[:, :, :d], norm
                )
                rows[i].append((e, block))
        blocks = []
        indices = []
        indptr = [0]
        for row in rows:
            for e, block in sorted(row, key=lambda pair: pair[0]):
                indices.extend(range(e * mesh.nfield, (e + 1) * mesh.nfield))
                blocks.append(block)
            indptr.append(len(indices))
        self.near = bsr_matrix(
            (np.concatenate(blocks), indices, indptr),
            shape=(len(rows) * n, len(rows) * 2 * n),
        )

    def translation(self, a, b):
        grid = self.ch.grid
        q = self.ch.q
        n = self.kernel.dimension + 1
        delta = (
            (a.center - b.center)
            + a.half * grid[:, None, :]
            - b.half * grid[None, :, :]
        )
        G, D = coefficients(self.kernel, delta)
        return np.ascontiguousarray(
            np.concatenate((G, D.reshape(q, q, n, -1)), axis=-1).transpose(0, 2, 1, 3)
        ).reshape(q * n, -1)

    def apply(self, u, f, normal_load=0.0):
        count, n = u.shape
        fields = np.column_stack((f, u))
        out = (self.near @ fields.ravel()).reshape(count, n) + normal_load * self.normal
        for targets, sources, block, norm in self.projected:
            out[targets] += (block @ fields[sources].ravel()).reshape(
                -1, n
            ) + normal_load * norm
        if not self.groups:
            return out
        q = self.ch.q
        d = n - 1
        M = np.zeros((len(self.plan.source_nodes), q, n * n))
        L = np.zeros((len(self.plan.target_nodes), q, n))
        for node, ids, P in self.leaves:
            m = M[node]
            m[:, :n] = P[:, 0] @ f[ids]
            if normal_load:
                m[:, :d] += normal_load * P[:, 1:].sum(axis=2)
            m[:, n:] = np.einsum("qji,ib->qbj", P[:, 1:], u[ids]).reshape(q, -1)
        for a, b, B in self.up:
            M[a] += (B.T @ M[b].reshape(q, -1)).reshape(M[a].shape)
        for key, (a, b), targets, sources in self.groups:
            K = self.cache.get(key)
            if K is None:
                K = self.translation(a, b)
                if K.nbytes + self.cache_bytes <= self.translation_budget:
                    self.cache[key] = K
                    self.cache_bytes += K.nbytes
            for start in range(0, len(sources), 16):
                ix = slice(start, start + 16)
                vals = M[sources[ix]].reshape(len(sources[ix]), -1) @ K.T
                np.add.at(L, targets[ix], vals.reshape(-1, q, n))
        for a, b, B in self.down:
            L[b] += B @ L[a]
        for node, ids, B in self.targets:
            out[ids] += B @ L[node]
        return out
