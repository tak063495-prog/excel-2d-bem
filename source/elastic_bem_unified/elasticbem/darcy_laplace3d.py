"""CPU Laplace FMM and independent panel audit for planar constant triangles."""

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csc_matrix
from threadpoolctl import ThreadpoolController


def make_layer(op):
    if op.d != 3 or op.shift or op.mesh.order != 0:
        return None
    try:
        from fmm3dpy import lfmm3d
    except (ImportError, OSError):
        return None
    return LaplacePanels(op, lfmm3d)


class LaplacePanels:
    def __init__(self, op, fmm):
        from .seepage import _kernel

        self.op, self.fmm = op, fmm
        mesh = op.mesh
        self.x = mesh.x
        self.threads = ThreadpoolController().select(user_api="openmp")
        self.targets = np.asfortranarray(mesh.x.T)
        self.norm = mesh.normal
        self.area = op.area
        # Positive symmetric degree-four triangle rule without a centroid node.
        bary = []
        weights = []
        for a, w in (
            (0.445948490915965, 0.223381589678011),
            (0.091576213509771, 0.109951743655322),
        ):
            bary.extend([[a, a], [1 - 2 * a, a], [a, 1 - 2 * a]])
            weights.extend([w] * 3)
        self.low_w = np.array(weights)
        self.charge_weights = self.area[:, None] * self.low_w
        # Constant triangles have an affine geometric map.
        edges = mesh.curves[:, 1:3] - mesh.curves[:, :1]
        self.low = mesh.curves[:, :1] + np.asarray(bary) @ edges
        self.sources = np.asfortranarray(self.low.reshape(-1, 3).T)
        param, qw = mesh.regular_rule()
        # The all-pairs audit below uses the original regular rule and restores
        # its adaptive self/near integrals, independently of the six-point FMM.
        self.high = mesh.curves[:, :1] + param @ edges
        self.high_w = qw / qw.sum()
        tree = cKDTree(self.x)
        # Query by source radius to support variable panel sizes.
        lengths = mesh.element_length
        lists = tree.query_ball_point(self.x, 3 * lengths)
        indptr = np.r_[0, np.cumsum([len(ids) for ids in lists])]
        indices = np.empty(indptr[-1], dtype=np.int32)
        low_s, low_d, ex_s, ex_d = (np.empty(indptr[-1]) for _ in range(4))
        audit_rows, audit_cols = [], []
        audit_single, audit_double = [], []
        near_cache = {}
        for e, targets in enumerate(lists):
            ids = np.asarray(targets, dtype=int)
            target = self.x[ids]
            height = (target - self.x[e]) @ self.norm[e]
            sl, dl = self._integrals(
                target, self.low[e], self.low_w, self.area[e], height
            )
            sh, dh = self._integrals(
                target, self.high[e], self.high_w, self.area[e], height
            )
            s, d = sh.copy(), dh.copy()
            bounds = mesh.v[e]
            gaps = np.maximum(np.maximum(bounds[0] - target, target - bounds[1]), 0.0)
            for j in np.flatnonzero(np.linalg.norm(gaps, axis=1) <= 0.2 * lengths[e]):
                own = ids[j] == e
                key = (
                    edges[e].tobytes(),
                    (mesh.curves[e, 0] - target[j]).tobytes(),
                    own,
                )
                if key in near_cache:
                    s[j], d[j] = near_cache[key]
                else:
                    at = mesh.param_nodes[0] if own else None
                    p, w = mesh.integration_rule(
                        e,
                        target[j],
                        self_param=at,
                        level=max(2, mesh.boundary_de_level),
                    )
                    _, jac, norm = mesh.geometry(e, p)
                    delta = mesh.separation(e, p, target[j], self_param=at)
                    dist = np.linalg.norm(delta, axis=1)
                    v, g = _kernel(3, dist, op.length, 0.0)
                    s[j] = (w * jac) @ v
                    d[j] = (
                        0.0
                        if own
                        else (w * jac * g / dist) @ np.einsum("ij,ij->i", delta, norm)
                    )
                    if len(near_cache) < 8192:
                        near_cache[key] = (s[j], d[j])
                audit_rows.append(ids[j])
                audit_cols.append(e)
                audit_single.append(s[j] - sh[j])
                audit_double.append(d[j] - dh[j])
            entries = slice(indptr[e], indptr[e + 1])
            indices[entries] = ids
            low_s[entries], low_d[entries] = s - sl, d - dl
            ex_s[entries], ex_d[entries] = s, d
        shape = (mesh.ne, mesh.ne)

        def sparse(v, r, c):
            return csr_matrix((v, (r, c)), shape=shape)

        self.correct_s, self.correct_d, self.single, self.double = (
            csc_matrix((data, indices, indptr), shape=shape)
            for data in (low_s, low_d, ex_s, ex_d)
        )
        self.audit_s = sparse(audit_single, audit_rows, audit_cols)
        self.audit_d = sparse(audit_double, audit_rows, audit_cols)
        self.jump = self._layer(np.ones(mesh.ne), np.zeros(mesh.ne))
        self.audit_jump = None

    @staticmethod
    def _integrals(x, y, w, area, height):
        r = cdist(x, y)
        inv = np.divide(1.0, r, out=np.zeros_like(r), where=r != 0.0)
        return (
            area / (4 * np.pi) * (inv @ w),
            area / (4 * np.pi) * height * ((inv**3) @ w),
        )

    def _layer(self, h, scaled):
        weights = self.charge_weights
        charge = (weights * scaled[:, None]).ravel()
        dip = np.asfortranarray(
            ((weights * h[:, None])[:, :, None] * self.norm[:, None, :])
            .reshape(-1, 3)
            .T
        )
        with self.threads.limit(limits=1):
            out = self.fmm(
                eps=1e-8,
                sources=self.sources,
                targets=self.targets,
                charges=charge,
                dipvec=dip,
                pgt=1,
            )
        if out.ier:
            raise RuntimeError(f"Laplace FMM error {out.ier}")
        return (
            np.asarray(out.pottarg).reshape(-1)
            + self.correct_s @ scaled
            + self.correct_d @ h
        )

    def apply(self, h, j):
        return self._layer(h, j / self.op.k) - self.jump * h

    def audit(self, h, j):
        """Direct high-order quadrature on every panel, without multipoles."""
        dh = self.audit_d @ h
        sj = self.audit_s @ (j / self.op.k)
        jump = (
            np.asarray(self.audit_d.sum(axis=1)).ravel()
            if self.audit_jump is None
            else self.audit_jump
        )
        # Bound distance-array temporaries independently of total panel count.
        q = len(self.high_w)
        # Keep the same work-array ceiling for higher user-selected quadrature orders.
        panel_batch = min(256, max(1, 589824 // (16 * q)))
        for a in range(0, len(h), 16):
            rows = slice(a, a + 16)
            x = self.x[rows]
            for b in range(0, len(h), panel_batch):
                cols = slice(b, b + panel_batch)
                r = cdist(x, self.high[cols].reshape(-1, 3))
                inv = np.divide(1.0, r, out=r, where=r != 0.0).reshape(len(x), -1, q)
                w = self.area[cols] / (4 * np.pi)
                S = (inv @ self.high_w) * w
                height = np.einsum(
                    "tsd,sd->ts", x[:, None, :] - self.x[cols], self.norm[cols]
                )
                cube = inv * inv
                cube *= inv
                D = (cube @ self.high_w) * (w * height)
                dh[rows] += D @ h[cols]
                sj[rows] += S @ (j[cols] / self.op.k)
                if self.audit_jump is None:
                    jump[rows] += D.sum(axis=1)
        self.audit_jump = jump
        return dh - jump * h, sj
