"""Opt-in fast builds for the slip-surface DD contact problem (ClosedInterface / OpeningInterface).

The default backend ``dense`` is untouched (contact.py keeps its original arithmetic). The opt-in backends
reuse the repository's existing P7 FMM components unchanged:

* ``gravity_fmm``: dense boundary operator and LU as before, but the gravity load vector at the boundary
  field nodes is evaluated with ``gravity_fmm.GravityFMM`` (Chebyshev source FMM, far field by M2M/M2L/L2L,
  near panels by the same adaptive quadrature as ``gravity.boundary_rhs``). The system matrix is assembled
  directly from G/H with the sparse unknown maps (no n matvecs).
* ``fmm``: additionally the boundary operator is ``operators.FMM`` (Chebyshev kernel-independent FMM with
  exact near blocks); no dense matrix is formed. Linear solves (bonded state and the 2*count jump responses)
  use a batched right-preconditioned GMRES whose preconditioner is a sparse LU of the near-field system.

Selected by ClosedInterface(model, backend=...) or the environment variable DD_BEM_BACKEND
(dense | gravity_fmm | fmm | auto). ``auto`` asks choose_operator per region at setup:
regions whose cost model prefers dense keep dense operators and run the direct LU build
(all-dense), while any region preferring fmm switches the whole build to the batched
GMRES + near-factorization solve, with per-region operators exactly as selected (dense
regions contribute their full matrices as the ``near`` system block in GMRES builds, or
keep the direct LU assembly when every region selected dense).
Expected GMRES iterations feed the model via DD_BEM_AUTO_ITERS (default 120); auto uses
the never-thrash warm cache (cache_mb=None), explicit backends keep the legacy default.
On the all-dense selection the solve equals the gravity_fmm backend bit for bit: the gravity
load vector is FMM-evaluated in every opt-in backend (gravity_rhs), so auto agrees with the
dense reference inside the gravity-FMM band (1.0e-6 on the coarse validation mesh; ~1e-9 on
production meshes) instead of the dense's machine-precision band.
Other controls (environment): DD_BEM_FMM_P (8), DD_BEM_FMM_THETA (.35),
DD_BEM_FMM_LEAF (24), DD_BEM_GRAV_P (8), DD_BEM_GRAV_THETA (.5), DD_BEM_GRAV_LEAF (4),
DD_BEM_GMRES_RTOL (1e-12), DD_BEM_GMRES_RESTART (60), DD_BEM_BLOCK (32).
FMM is a linear approximation of fixed operators; the Coulomb law and the path algorithm are unchanged.
The FMM error is not certified here: results must be compared with the dense backend (see
validation/slip_surface_dd/2026-12-06/fmm/)."""
import os
import time

import numpy as np
from scipy.sparse import coo_matrix, csc_matrix, csr_matrix, block_diag, bsr_matrix
from scipy.sparse.linalg import splu

from ..gravity_fmm import GravityFMM
from ..material import kernels

BACKENDS = ("dense", "gravity_fmm", "fmm", "auto")


def env(name, default, kind=float):
    value = os.environ.get(name)
    return default if value in (None, "") else kind(value)


def selected_backend(backend=None):
    backend = backend or os.environ.get("DD_BEM_BACKEND", "dense") or "dense"
    if backend not in BACKENDS:
        raise ValueError(f"DD backend must be one of {BACKENDS}.")
    return backend


def operator_settings():
    return dict(backend="fmm", p=env("DD_BEM_FMM_P", 8, int), theta=env("DD_BEM_FMM_THETA", .35),
                leaf=env("DD_BEM_FMM_LEAF", 24, int))


def auto_settings():
    """Solver settings for model['solver'] under backend 'auto': build() feeds these to
    choose_operator(backend='auto') per region (p/theta/leaf from the DD env controls,
    expected_iterations from DD_BEM_AUTO_ITERS, warm never-thrash cache via cache_mb=None)."""
    return dict(backend="auto", p=env("DD_BEM_FMM_P", 8, int), theta=env("DD_BEM_FMM_THETA", .35),
                leaf=env("DD_BEM_FMM_LEAF", 24, int), cache_mb=None,
                expected_iterations=env("DD_BEM_AUTO_ITERS", 120, int))


class DisplacementGravityFMM(GravityFMM):
    """GravityFMM whose near panels integrate only the displacement (the boundary load needs no gradient).

    Same adaptive near rule (orders 12..128, two successive agreements) as GravityFMM._near and
    gravity.boundary_rhs, but the gradient kernel is not evaluated; the convergence test uses the
    displacement only (as boundary_rhs does). Far field, moments and the 2D log correction are inherited."""

    def _near(self, x, e, known=None):
        x = x - self.offset; mesh = self.mesh; d = self.d
        matching = known is not None and known[0] == e
        if matching:
            x = mesh.x[e * mesh.nfield + known[1]]
        normal = mesh.normal[e * mesh.nfield]
        if np.all((mesh.curves[e] - x) @ normal == 0):
            return np.zeros(d + d * d)
        if matching:
            param = mesh.param_nodes[known[1]]; own = True
        else:
            param, distance = mesh.closest(e, x)
            own = distance <= 16 * np.finfo(float).eps * mesh.scale
        if own and d == 3:
            raise NotImplementedError("2D only.")
        previous = None; consecutive = 0
        for level in range(self.max_level + 1):
            order = [12, 20, 32, 48, 72, 112, 128][level]
            s, w = mesh.integration_rule(e, x, self_param=param if own else None, level=level, order=order)
            self._budget(len(w)); self.near_evaluations += len(w)
            y, j, n = mesh.geometry(e, s)
            if own and np.any(np.all(y == x, axis=1)):
                y = mesh.separation(e, s, x, param); target = np.zeros(d)
            else:
                target = x
            rn = np.einsum("qi,qi->q", y - target, n)
            U = kernels(target[None], y, self.mat, traction=False)[0][0]
            trial = .5 * np.einsum("q,qij,j->i", w * j * rn, U, self.mat.body_force)
            if previous is not None:
                change = np.abs(trial - previous)
                ok = np.all(change <= self.atol / mesh.ne + self.rtol * np.abs(trial))
                consecutive = consecutive + 1 if ok else 0
                if consecutive >= 2:
                    self.near_change = max(self.near_change, float(max(change)))
                    return np.r_[trial, np.zeros(d * d)]
            previous = trial
        raise RuntimeError(f"Gravity FMM near quadrature unmet at panel {e}; change {max(change):g}.")


def gravity_rhs(region, **override):
    """Boundary gravity vector by the (displacement-only) GravityFMM."""
    mesh, mat = region["mesh"], region["mat"]
    if mat.gamma == 0:
        return np.zeros_like(mesh.x), dict(active=False)
    kw = dict(p=env("DD_BEM_GRAV_P", 8, int), leaf=env("DD_BEM_GRAV_LEAF", 4, int), theta=env("DD_BEM_GRAV_THETA", .5))
    kw.update(override)
    op = DisplacementGravityFMM(mesh, mat, mesh.x, max_points=200_000_000, **kw)
    u, _ = op.evaluate()
    return u, op.report


def unknown_maps(action):
    """Sparse maps z -> stacked boundary displacement / traction fields (same as BoundaryActions.decode)."""
    d, n = action.d, action.n
    offsets = action.offsets
    ru, cu, vu, rt, ct, vt = [], [], [], [], [], []
    for kind, nodes, c, scale in action.groups:
        if kind == "external":
            k, i = nodes[0]
            mask = action.regions[k]["mask"][i]
            for q in range(d):
                row = offsets[k] + d * i + q
                if mask[q]:
                    rt.append(row); ct.append(c + q); vt.append(scale)
                else:
                    ru.append(row); cu.append(c + q); vu.append(1.)
        else:
            (a, i), (b, j) = nodes
            for q in range(d):
                ra, rb = offsets[a] + d * i + q, offsets[b] + d * j + q
                ru += [ra, rb]; cu += [c + q, c + q]; vu += [1., 1.]
                rt += [ra, rb]; ct += [c + d + q, c + d + q]; vt += [scale, -scale]
    Cu = coo_matrix((vu, (ru, cu)), shape=(n, n)).tocsr()
    Ct = coo_matrix((vt, (rt, ct)), shape=(n, n)).tocsr()
    return Cu, Ct


def raw_many(op, t, u):
    """operators.FMM.raw for m right-hand sides at once: t, u of shape (nodes, d, m)."""
    q = op.cheb.q; d = op.mesh.dimension; nc = d + d * d; m = t.shape[2]; nn = len(op.nodes)
    M = np.zeros((nn, q, nc, m)); L = np.zeros((nn, q, d, m))
    for node in op.leaves:
        M[node.number, :, :d] = np.einsum("qa,adm->qdm", node.source_t, t[node.ids])
        M[node.number, :, d:] = np.einsum("ank,njm->ajkm", node.source_un, u[node.ids]).reshape(q, d * d, m)
    for node in reversed(op.nodes):
        for c, B in zip(node.children, getattr(node, "transfer", [])):
            M[node.number] += np.tensordot(B.T, M[c.number], 1)
    for a, b, targets, sources in op.groups:
        X = M[sources].transpose(0, 3, 1, 2).reshape(len(sources) * m, q * nc)
        fields = (X @ op.m2l(a, b).T).reshape(len(sources), m, q, d).transpose(0, 2, 3, 1)
        np.add.at(L, targets, fields)
    for node in op.nodes:
        for c, B in zip(node.children, getattr(node, "transfer", [])):
            L[c.number] += np.tensordot(B, L[node.number], 1)
    out = np.zeros((len(op.mesh.x), d, m))
    for node in op.leaves:
        out[node.ids] += np.tensordot(node.target, L[node.number], 1)
    nf = len(op.mesh.x) * d
    out += (op.Gnear @ t.reshape(nf, m) + op.Tnear @ u.reshape(nf, m)).reshape(out.shape)
    return out


def apply_many(op, t, u):
    """op.apply(t, u) for many vectors (FMM: far + near + diagonal correction; Dense: matrices)."""
    if hasattr(op, "Gmatrix"):
        nf = t.shape[0] * t.shape[1]
        return (op.Gmatrix @ t.reshape(nf, -1) + op.Hmatrix @ u.reshape(nf, -1)).reshape(t.shape)
    return raw_many(op, t, u) + np.einsum("nij,njm->nim", op.correction, u)


class FastLinear:
    """Linear algebra of the contact build for the opt-in backends."""

    def __init__(self, closed, backend):
        self.c = closed; self.backend = backend; action = closed.boundary
        self.action = action; self.d = action.d; self.n = action.n
        self.Cu, self.Ct = unknown_maps(action)
        self.stats = dict(backend=backend, n=self.n, gmres_columns=0, gmres_iterations_max=0,
                          gmres_matvec_blocks=0, gmres_true_residual_max=0.)
        # ``auto`` resolves per-region at setup: the cost model may have ended every region on dense
        # (then the direct LU assembly runs, like gravity_fmm) or left fmm ops (then GMRES runs, exactly
        # like backend fmm). A dense-picked region in a GMRES build contributes its full matrices as its
        # exact ``near`` system block. backend "dense" never reaches FastLinear.
        direct = {"gravity_fmm": True, "fmm": False}.get(backend)
        if backend == "auto":
            direct = all(hasattr(r["op"], "Gmatrix") for r in action.regions)
            self.stats["auto_direct"] = bool(direct)
            # report the ACTUAL per-region operator types (they equal the cost-model selections
            # whenever ops were built by build()/choose_operator per selection, as in real runs)
            self.stats["auto_backends"] = ["dense" if hasattr(r["op"], "Gmatrix") else "fmm"
                                           for r in action.regions]
        if direct is None:
            raise ValueError(f"FastLinear backend must be 'gravity_fmm', 'fmm' or 'auto', got {backend!r}.")
        self.direct = direct
        t0 = time.perf_counter()
        if direct:
            rows = []
            for k, r in enumerate(action.regions):
                s = slice(action.offsets[k], action.offsets[k + 1]); op = r["op"]
                rows.append((self.Cu[s].T @ op.Hmatrix.T).T - (self.Ct[s].T @ op.Gmatrix.T).T)
            from scipy.linalg import lu_factor
            self.matrix = np.vstack(rows); self.factor = lu_factor(self.matrix)
        else:
            blocks = []
            for r in action.regions:
                op = r["op"]; nf = len(r["mesh"].x) * self.d; d = self.d
                if hasattr(op, "Gmatrix"):
                    # A dense-picked region has no far field: its full matrices ARE its exact near block.
                    blocks.append((csr_matrix(op.Hmatrix), csr_matrix(op.Gmatrix)))
                else:
                    corr = bsr_matrix((op.correction, np.arange(len(op.mesh.x)), np.arange(len(op.mesh.x) + 1)), shape=(nf, nf))
                    blocks.append(((op.Tnear + corr).tocsr(), op.Gnear.tocsr()))
            H = block_diag([h for h, g in blocks], format="csr"); G = block_diag([g for h, g in blocks], format="csr")
            self.near = csc_matrix(H @ self.Cu - G @ self.Ct)
            self.lu = splu(self.near, permc_spec="COLAMD")
            self.stats["near_nnz"] = int(self.near.nnz)
        self.stats["factor_s"] = time.perf_counter() - t0

    # --- operator on many unknown vectors -------------------------------------------------------
    def matvec_many(self, Z):
        if self.direct:
            return self.matrix @ Z
        U = self.Cu @ Z; T = self.Ct @ Z; out = np.empty_like(Z); a = self.action
        for k, r in enumerate(a.regions):
            s = slice(a.offsets[k], a.offsets[k + 1]); nk = len(r["mesh"].x)
            out[s] = apply_many(r["op"], -T[s].reshape(nk, self.d, -1), U[s].reshape(nk, self.d, -1)).reshape(-1, Z.shape[1])
        self.stats["gmres_matvec_blocks"] += 1
        return out

    def solve(self, B):
        B = np.asarray(B, float)
        if self.direct:
            from scipy.linalg import lu_solve
            return lu_solve(self.factor, B)
        vec = B.ndim == 1
        B2 = B[:, None] if vec else B
        block = env("DD_BEM_BLOCK", 32, int)
        X = np.hstack([self._gmres(B2[:, s:s + block]) for s in range(0, B2.shape[1], block)]) if B2.shape[1] else B2.copy()
        return X[:, 0] if vec else X

    def _gmres(self, B):
        """Batched right-preconditioned restarted GMRES (independent Krylov spaces, shared matvecs)."""
        rtol = env("DD_BEM_GMRES_RTOL", 1e-12); restart = env("DD_BEM_GMRES_RESTART", 60, int)
        max_cycles = 20
        m = B.shape[1]; n = self.n
        bnorm = np.linalg.norm(B, axis=0); bnorm[bnorm == 0] = 1.
        X = self.lu.solve(B)
        total = 0
        for cycle in range(max_cycles):
            R = B - self.matvec_many(X)
            beta = np.linalg.norm(R, axis=0)
            if np.all(beta <= rtol * bnorm):
                break
            V = np.zeros((restart + 1, n, m)); Hh = np.zeros((restart + 1, restart, m))
            cs = np.zeros((restart, m)); sn = np.zeros((restart, m)); g = np.zeros((restart + 1, m)); g[0] = beta
            V[0] = R / np.where(beta > 0, beta, 1.)
            done = beta <= rtol * bnorm; k_used = 0
            for k in range(restart):
                W = self.matvec_many(self.lu.solve(V[k])); total += 1
                for j in range(k + 1):
                    h = np.einsum("nm,nm->m", W, V[j]); Hh[j, k] = h; W -= V[j] * h
                for j in range(k + 1):  # reorthogonalise once (classical twice is enough here)
                    h = np.einsum("nm,nm->m", W, V[j]); Hh[j, k] += h; W -= V[j] * h
                hn = np.linalg.norm(W, axis=0); Hh[k + 1, k] = hn
                V[k + 1] = W / np.where(hn > 0, hn, 1.)
                for j in range(k):
                    a, b = Hh[j, k].copy(), Hh[j + 1, k].copy()
                    Hh[j, k] = cs[j] * a + sn[j] * b; Hh[j + 1, k] = -sn[j] * a + cs[j] * b
                a, b = Hh[k, k], Hh[k + 1, k]; rr = np.hypot(a, b); rr[rr == 0] = 1.
                cs[k], sn[k] = a / rr, b / rr
                Hh[k, k] = cs[k] * a + sn[k] * b; Hh[k + 1, k] = 0.
                g[k + 1] = -sn[k] * g[k]; g[k] = cs[k] * g[k]
                k_used = k + 1
                done = done | (np.abs(g[k + 1]) <= .1 * rtol * bnorm)
                if np.all(done):
                    break
            Y = np.zeros((k_used, m))
            for col in range(m):
                if beta[col] > 0:
                    Y[:, col] = np.linalg.solve(np.triu(Hh[:k_used, :k_used, col]), g[:k_used, col])
            X += self.lu.solve(np.einsum("knm,km->nm", V[:k_used], Y))
        R = B - self.matvec_many(X)
        res = float(np.max(np.linalg.norm(R, axis=0) / bnorm))
        st = self.stats; st["gmres_columns"] += m; st["gmres_iterations_max"] = max(st["gmres_iterations_max"], total)
        st["gmres_true_residual_max"] = max(st["gmres_true_residual_max"], res)
        if not res <= max(10 * rtol, 1e-10):
            raise RuntimeError(f"Batched GMRES did not reach the tolerance (true relative residual {res:.3e}).")
        return X

    def jump_response(self, directions):
        """Solution response to a unit nodal displacement jump along ``directions`` (one per pair).
        Cached per direction set: every OpeningInterface built on the same closed problem reuses it."""
        key = np.asarray(directions, float).tobytes()
        cache = self.__dict__.setdefault("_jump_cache", {})
        if key not in cache:
            cache[key] = self._jump_response(directions)
        return cache[key].copy()

    def _jump_response(self, directions):
        a = self.action; count = len(a.pairs)
        rhs = np.zeros((self.n, count))
        by_region = {}
        for col, (ra, i, rb, j) in enumerate(a.pairs):
            by_region.setdefault(ra, []).append((col, i))
        for k, items in by_region.items():
            op = a.regions[k]["op"]; nk = len(a.regions[k]["mesh"].x); s = slice(a.offsets[k], a.offsets[k + 1])
            block = env("DD_BEM_BLOCK", 32, int)
            for b0 in range(0, len(items), block):
                part = items[b0:b0 + block]
                U = np.zeros((nk, self.d, len(part)))
                for m_, (col, i) in enumerate(part):
                    U[i, :, m_] = directions[col]
                Hu = apply_many(op, np.zeros_like(U), U).reshape(-1, len(part))
                rhs[s, [col for col, i in part]] = Hu
        return self.solve(-rhs)
