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
from scipy.linalg import LinAlgError, solve_triangular
from scipy.sparse import coo_matrix, csc_matrix, csr_matrix, block_diag, bsr_matrix
from scipy.sparse.linalg import splu

from ..gravity_fmm import GravityFMM
from ..gravity import measure
from ..material import kernels
from ..rules import de01
from ..source_fmm import SourceFMM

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
    """GravityFMM that evaluates only displacement (the boundary load needs no gradient).

    Uses ``SourceFMM(..., mode='displacement')`` for the far field so gradient M2L kernels are
    never formed, and batches non-near-singular 2D near panels while keeping the exact same
    adaptive quadrature rule (orders 12..128, two successive agreements) and 2D log correction."""

    def __init__(self, mesh, mat, targets, *, p=None, leaf=16, theta=.35,
                 rtol=1e-10, atol=1e-13, max_level=6,
                 cache_mb=128., memory_mb=512., max_points=5_000_000):
        super().__init__(mesh, mat, targets, p=p, leaf=leaf, theta=theta,
                         rtol=rtol, atol=atol, max_level=max_level,
                         cache_mb=cache_mb, memory_mb=memory_mb, max_points=max_points)
        import hashlib
        geometry = hashlib.sha256(self.mesh.curves.tobytes()).hexdigest()
        self.engine = SourceFMM(
            self.plan, self.mat, p=self.engine.cheb.p,
            mode="displacement", cache_mb=cache_mb, memory_mb=memory_mb,
            source_kind="constant_gravity_surface",
            accuracy_tag=f"quadrature:{geometry}:{float(rtol).hex()}:{float(atol).hex()}:{max_level}")

    def _near_singular(self, x, e, param, dist, own):
        """Adaptive 2D displacement near integral using a precomputed closest point."""
        mesh = self.mesh; d = self.d
        if own and d == 3:
            raise NotImplementedError("2D only.")
        orders = (12, 20, 32, 48, 72, 112, 128)
        s0 = float(param[0])
        if not own:
            speed = np.linalg.norm(mesh.derivatives(e, param[None])[0], ord=2)
            delta = dist / max(speed, 1e-300)
        previous = None; consecutive = 0
        for level in range(self.max_level + 1):
            if own:
                g, w = de01(level); pts = []; wts = []
                for sign, extent in ((-1, s0 + 1.), (1, 1. - s0)):
                    if extent <= 0:
                        continue
                    a = s0 + sign * extent * g; keep = np.abs(a - s0) > 1e-12
                    pts.append(a[keep, None]); wts.append(extent * w[keep])
                s, w = np.concatenate(pts), np.concatenate(wts)
            elif dist / mesh.element_length[e] > .2:
                s, w = mesh.regular_rule(orders[level])
            else:
                g, w = de01(level); pts = []; wts = []
                d_eff = max(delta, 1e-15)
                for sign, extent in ((-1, s0 + 1.), (1, 1. - s0)):
                    if extent <= 0:
                        continue
                    upper = np.arcsinh(extent / d_eff); a = delta * np.sinh(upper * g)
                    pts.append((s0 + sign * a)[:, None]); wts.append(delta * np.cosh(upper * g) * upper * w)
                s, w = np.concatenate(pts), np.concatenate(wts)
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
                    return trial
            previous = trial
        raise RuntimeError(f"Gravity FMM near quadrature unmet at panel {e}; change {max(change):g}.")

    def _near(self, x, e, known=None):
        x = x - self.offset; mesh = self.mesh; d = self.d
        matching = known is not None and known[0] == e
        if matching:
            x = mesh.x[e * mesh.nfield + known[1]]
        normal = mesh.normal[e * mesh.nfield]
        if np.all((mesh.curves[e] - x) @ normal == 0):
            return np.zeros(d + d * d)
        if matching:
            param = mesh.param_nodes[known[1]]; dist = 0.; own = True
        else:
            param, dist = mesh.closest(e, x)
            own = dist <= 16 * np.finfo(float).eps * mesh.scale
        return np.r_[self._near_singular(x, e, param, dist, own), np.zeros(d * d)]

    def evaluate(self):
        start = time.perf_counter(); d = self.d; self.points = 0
        self.near_evaluations = 0; self.near_change = 0.
        if self.mat.gamma == 0:
            self.report = dict(active=False, quadrature_converged=True, fmm_error_certified=False,
                               total_seconds=time.perf_counter() - start, global_dense_matrix=False)
            return np.zeros((len(self.plan.targets), d)), np.zeros((len(self.plan.targets), d, d))
        if not self.moments:
            self._moments()
        far = self.engine.far(self.moments, channels=d + 1)
        factors = np.c_[np.ones(len(far)), self.plan.targets]
        action = .5 * np.einsum("nc,nco->no", factors, far)
        mesh = self.mesh; mat = self.mat
        if d == 2:
            orders = (12, 20, 32, 48, 72, 112, 128)
            nu = mat.effective_nu; c_pref = .5 / (8 * np.pi * mat.mu * (1 - nu))
            c_log = -.5 * (3 - 4 * nu); inv_ref2 = 1. / (mat.log_reference * mat.log_reference)
            bf0, bf1 = float(mat.body_force[0]), float(mat.body_force[1])
            atol_panel = self.atol / mesh.ne
            eps_own = 16 * np.finfo(float).eps * mesh.scale
            owned_elem = np.full(len(self.plan.targets), -1, dtype=int)
            for idx, known in enumerate(self.owned_targets):
                if known is not None:
                    owned_elem[idx] = known[0]
            by_panel = {}
            for a, b in self.plan.near:
                for e in b.ids:
                    by_panel.setdefault(int(e), []).append(a.ids)
            for e, chunks in by_panel.items():
                tids = chunks[0] if len(chunks) == 1 else np.concatenate(chunks)
                X = self.plan.targets[tids] - self.offset
                normal = mesh.normal[e * mesh.nfield]
                curve = mesh.curves[e]
                coplanar = np.all(((curve[None, :, :] - X[:, None, :]) @ normal) == 0, axis=1)
                if np.all(coplanar):
                    continue
                if np.any(coplanar):
                    keep = ~coplanar; tids = tids[keep]; X = X[keep]
                is_match = owned_elem[tids] == e
                sup0, sup1 = mesh.v[e * mesh.nfield]
                dx = np.maximum(np.maximum(sup0 - X, X - sup1), 0.)
                bound = np.hypot(dx[:, 0], dx[:, 1])
                thresh = .2 * mesh.element_length[e]
                is_reg = (~is_match) & (bound > thresh)
                reg_tids = [tids[is_reg]] if np.any(is_reg) else []
                reg_X = [X[is_reg]] if np.any(is_reg) else []
                for pos in np.flatnonzero(~is_reg):
                    ti = int(tids[pos])
                    if is_match[pos]:
                        known = self.owned_targets[ti]
                        xi = mesh.x[e * mesh.nfield + known[1]]
                        if np.all((curve - xi) @ normal == 0):
                            continue
                        action[ti] += self._near_singular(xi, e, mesh.param_nodes[known[1]], 0., True)
                    else:
                        xi = X[pos]
                        param, dist = mesh.closest(e, xi)
                        if dist > thresh:
                            reg_tids.append(np.array([ti], dtype=int))
                            reg_X.append(xi[None, :])
                        else:
                            own = dist <= eps_own
                            action[ti] += self._near_singular(xi, e, param, dist, own)
                if not reg_tids:
                    continue
                act_tids = reg_tids[0] if len(reg_tids) == 1 else np.concatenate(reg_tids)
                act_X = reg_X[0] if len(reg_X) == 1 else np.vstack(reg_X)
                prev = None; consec = np.zeros(len(act_tids), dtype=int)
                for level in range(self.max_level + 1):
                    s, w = mesh.regular_rule(orders[level])
                    y, j, n = mesh.geometry(e, s)
                    wj = w * j
                    self._budget(len(act_tids) * len(w)); self.near_evaluations += len(act_tids) * len(w)
                    rx = y[None, :, 0] - act_X[:, None, 0]
                    ry = y[None, :, 1] - act_X[:, None, 1]
                    dist2 = rx * rx + ry * ry
                    if np.any(dist2 <= 0):
                        raise ValueError("Coincident kernel coordinates: use singular integration.")
                    rn = rx * n[None, :, 0] + ry * n[None, :, 1]
                    log_term = c_log * np.log(dist2 * inv_ref2)
                    rb_over_r2 = (rx * bf0 + ry * bf1) / dist2
                    w_rn = (c_pref * rn) * wj[None, :]
                    trial = np.empty((len(act_tids), 2))
                    trial[:, 0] = np.sum(w_rn * (log_term * bf0 + rb_over_r2 * rx), axis=1)
                    trial[:, 1] = np.sum(w_rn * (log_term * bf1 + rb_over_r2 * ry), axis=1)
                    if prev is not None:
                        change = np.abs(trial - prev)
                        ok = np.all(change <= atol_panel + self.rtol * np.abs(trial), axis=1)
                        consec = np.where(ok, consec + 1, 0)
                        done_now = consec >= 2
                        if np.any(done_now):
                            self.near_change = max(self.near_change, float(np.max(change[done_now])))
                            action[act_tids[done_now]] += trial[done_now]
                            rem = ~done_now
                            if not np.any(rem):
                                act_tids = act_tids[:0]
                                break
                            act_tids = act_tids[rem]; act_X = act_X[rem]
                            trial = trial[rem]; consec = consec[rem]
                    prev = trial
                if len(act_tids):
                    raise RuntimeError(f"Gravity FMM near quadrature unmet at panel {e}; change {float(np.max(change)):g}.")
            action += .5 * ((3 - 4 * nu) / (8 * np.pi * mat.mu * (1 - nu))) * measure(mesh) * mat.body_force
        else:
            for a, b in self.plan.near:
                for i in a.ids:
                    for e in b.ids:
                        action[i] += self._near(self.plan.targets[i], e, self.owned_targets[i])[:d]
        if not np.isfinite(action).all():
            raise RuntimeError("Nonfinite gravity FMM action.")
        self.report = dict(
            active=True, quadrature_converged=True, fmm_error_certified=False,
            independent_direct_comparison_required=True,
            moment_last_change=self.moment_change, near_last_change=self.near_change,
            evaluated_points=self.points, near_points=self.near_evaluations,
            relative_quadrature_tolerance=self.rtol, absolute_quadrature_tolerance=self.atol,
            setup_seconds=self.setup_seconds, total_seconds=time.perf_counter() - start,
            direct_near_pairs=self.plan.stats()["near_pairs"], **self.engine.stats())
        self.report["last_counts"]["P2P"] = self.plan.stats()["near_pairs"]
        self.report["scope"] = "displacement-only gravity action: far hierarchy, disjoint direct near blocks and exact 2D log correction"
        return action, np.zeros((len(self.plan.targets), d, d))


def gravity_rhs(region, **override):
    """Boundary gravity vector by the (displacement-only) GravityFMM."""
    if 'body_patches' in region:
        from ..body_patches import boundary_rhs
        from ..equilibrium import balance_rhs
        value,report=boundary_rhs(region)
        return balance_rhs(region,value),report
    mesh, mat = region["mesh"], region["mat"]
    if mat.gamma == 0:
        from ..equilibrium import balance_rhs
        return balance_rhs(region,np.zeros_like(mesh.x)), dict(active=False)
    kw = dict(p=env("DD_BEM_GRAV_P", 8, int), leaf=env("DD_BEM_GRAV_LEAF", 4, int), theta=env("DD_BEM_GRAV_THETA", .5))
    kw.update(override)
    op = DisplacementGravityFMM(mesh, mat, mesh.x, max_points=200_000_000, **kw)
    u, _ = op.evaluate()
    from ..equilibrium import balance_rhs
    return balance_rhs(region, u), op.report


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


def _many_plan(op, compress=False):
    """Lazily prepare contiguous 2D-BLAS leaf/tree/M2L tables for batched FMM evaluation on ``op``.

    When ``compress=True`` and all M2L kernels fit in ``op.cache_limit``, builds a shared
    low-rank target/source basis across ``op.groups`` (exact to ~1e-13..1e-14) so M2L streams
    compact projected matrices that stay in CPU cache during repeated GMRES matvecs.
    """
    plan = getattr(op, "_many_plan_cache", None)
    if plan is not None and (not compress or plan.get("compressed_tried")):
        return plan
    q = op.cheb.q; d = op.mesh.dimension; nc = d + d * d
    if plan is None:
        leaves = []
        for node in op.leaves:
            nleaf = len(node.ids)
            sun = np.ascontiguousarray(node.source_un.transpose(1, 2, 0).reshape(nleaf, d * q))
            leaves.append((node.number, node.ids, np.ascontiguousarray(node.source_t.T), sun,
                           np.ascontiguousarray(node.target.T)))
        up = []
        for node in reversed(op.nodes):
            transfers = getattr(node, "transfer", ())
            if transfers:
                up.append((node.number, [(c.number, np.ascontiguousarray(B)) for c, B in zip(node.children, transfers)]))
        down = []
        for node in op.nodes:
            transfers = getattr(node, "transfer", ())
            if transfers:
                down.append((node.number, [(c.number, np.ascontiguousarray(B.T)) for c, B in zip(node.children, transfers)]))
        warm = bool(getattr(op, "cache_warm", False))
        evictable = getattr(op, "cache_required", 0) > getattr(op, "cache_limit", 0)
        groups = []
        for a, b, targets, sources in op.groups:
            key = op.plan.key(a, b)
            K = op.m2l(a, b) if warm else None
            if len(sources) == 1:
                groups.append((K, key, a, b, int(targets[0]), int(sources[0]), True, True))
            else:
                uniq = len(np.unique(targets)) == len(targets)
                groups.append((K, key, a, b, targets, sources, False, uniq))
        plan = dict(leaves=leaves, up=up, down=down, groups=groups, evictable=evictable,
                    univ=None, compressed_tried=False)
        op._many_plan_cache = plan
    if compress and not plan["compressed_tried"]:
        plan["compressed_tried"] = True
        groups = plan["groups"]
        if groups and not plan["evictable"] and q * nc >= 32:
            Ks = [K if K is not None else op.m2l(a, b) for K, _, a, b, *_ in groups]
            rng = np.random.default_rng(0)
            k_p = min(16, max(4, (q * nc + 64) // len(Ks) + 2))
            O_src = rng.normal(size=(q * nc, k_p))
            O_tgt = rng.normal(size=(k_p, q * d))
            Ut, st, _ = np.linalg.svd(np.hstack([K @ O_src for K in Ks]), full_matrices=False)
            _, ss, Vs = np.linalg.svd(np.vstack([O_tgt @ K for K in Ks]), full_matrices=False)
            rt = int(np.sum(st > 1e-14 * st[0])) if len(st) and st[0] > 0 else 0
            rs = int(np.sum(ss > 1e-14 * ss[0])) if len(ss) and ss[0] > 0 else 0
            if 0 < rt and 0 < rs and rs * rt < .5 * (q * nc) * (q * d):
                PtT_old = np.ascontiguousarray(Ut[:, :rt].T)
                Ps_old = np.ascontiguousarray(Vs[:rs, :].T)
                K_small = [np.ascontiguousarray((PtT_old @ K @ Ps_old).T) for K in Ks]
                # Verify basis accuracy on sampled translation kernels before enabling.
                sample_idx = np.unique(np.linspace(0, len(Ks) - 1, min(8, len(Ks)), dtype=int))
                ok = True
                for idx in sample_idx:
                    K = Ks[idx]; knorm = np.linalg.norm(K)
                    if knorm > 0 and np.linalg.norm(PtT_old.T @ K_small[idx].T @ Ps_old.T - K) > 1e-12 * knorm:
                        ok = False; break
                if ok:
                    perm_s = np.arange(q * nc).reshape(q, nc).T.ravel()
                    perm_t = np.arange(q * d).reshape(q, d).T.ravel()
                    PtT = np.ascontiguousarray(PtT_old[:, perm_t])
                    Ps = np.ascontiguousarray(Ps_old[perm_s, :])
                    src_set = set(); tgt_set = set()
                    for _, _, _, _, targets, sources, is_single, _ in groups:
                        if is_single:
                            src_set.add(sources); tgt_set.add(targets)
                        else:
                            src_set.update(int(x) for x in sources); tgt_set.update(int(x) for x in targets)
                    src_nodes = np.array(sorted(src_set), dtype=int)
                    tgt_nodes = np.array(sorted(tgt_set), dtype=int)
                    src_map = {int(s): i for i, s in enumerate(src_nodes)}
                    tgt_map = {int(tg): i for i, tg in enumerate(tgt_nodes)}
                    n_pairs = sum(1 if g[6] else len(g[5]) for g in groups)
                    if n_pairs * rs * rt * 8 <= 32 * 1024 ** 2:
                        by_src = {}
                        for (_, _, _, _, targets, sources, is_single, _), ks in zip(groups, K_small):
                            if is_single:
                                by_src.setdefault(sources, []).append((targets, ks))
                            else:
                                for tg, sr in zip(targets, sources):
                                    by_src.setdefault(int(sr), []).append((int(tg), ks))
                        src_plan = [
                            (src_map[int(s)],
                             np.array([tgt_map[tg] for tg, _ in by_src[int(s)]], dtype=int),
                             np.ascontiguousarray(np.hstack([ks for _, ks in by_src[int(s)]])))
                            for s in src_nodes
                        ]
                        plan["univ"] = dict(Ps=Ps, PtT=PtT, rs=rs, rt=rt, src_nodes=src_nodes,
                                            tgt_nodes=tgt_nodes, src_plan=src_plan, grp_plan=None)
                    else:
                        grp_plan = []
                        for (_, _, _, _, targets, sources, is_single, is_unique), ks in zip(groups, K_small):
                            if is_single:
                                grp_plan.append((ks, tgt_map[targets], src_map[sources], True, True))
                            else:
                                t_loc = np.array([tgt_map[int(tg)] for tg in targets], dtype=int)
                                s_loc = np.array([src_map[int(sr)] for sr in sources], dtype=int)
                                grp_plan.append((ks, t_loc, s_loc, False, is_unique))
                        plan["univ"] = dict(Ps=Ps, PtT=PtT, rs=rs, rt=rt, src_nodes=src_nodes,
                                            tgt_nodes=tgt_nodes, src_plan=None, grp_plan=grp_plan)
    return plan


def _far_many(op, t, u, compress=False):
    """Far-field part of ``operators.FMM.raw`` for ``m`` right-hand sides at once.

    ``u`` has shape ``(nodes, d, m)``; ``t`` has shape ``(nodes, d, m)`` or ``None`` (treated as zero).
    ``compress=False`` always uses full M2L kernels, even when a compressed basis is cached.
    """
    q = op.cheb.q; d = op.mesh.dimension; nc = d + d * d; m = u.shape[2]; nn = len(op.nodes)
    plan = _many_plan(op, compress=compress)
    groups = plan["groups"]
    if not groups:
        return np.zeros((len(op.mesh.x), d, m))
    um = np.ascontiguousarray(u.transpose(2, 1, 0))  # (m, d, n)
    tm = None if t is None else np.ascontiguousarray(t.transpose(2, 1, 0))
    M = np.zeros((nn, m, nc, q))
    for num, ids, stT, sun, _ in plan["leaves"]:
        nleaf = len(ids)
        if tm is not None:
            M[num, :, :d, :] = (tm[:, :, ids].reshape(m * d, nleaf) @ stT).reshape(m, d, q)
        M[num, :, d:, :] = (um[:, :, ids].reshape(m * d, nleaf) @ sun).reshape(m, d * d, q)
    for num, children in plan["up"]:
        acc = M[num].reshape(m * nc, q)
        for cnum, B in children:
            acc += M[cnum].reshape(m * nc, q) @ B
    L = np.zeros((nn, m, d, q))
    univ = plan["univ"] if compress else None
    if univ is not None:
        Ps, PtT, rs, rt = univ["Ps"], univ["PtT"], univ["rs"], univ["rt"]
        src_nodes, tgt_nodes = univ["src_nodes"], univ["tgt_nodes"]
        Ms = (M[src_nodes].reshape(len(src_nodes) * m, nc * q) @ Ps).reshape(len(src_nodes), m, rs)
        Ls = np.zeros((len(tgt_nodes), m, rt))
        if univ["src_plan"] is not None:
            for si, t_loc, K_cat in univ["src_plan"]:
                Ls[t_loc] += (Ms[si] @ K_cat).reshape(m, len(t_loc), rt).transpose(1, 0, 2)
        else:
            for ks, t_loc, s_loc, is_single, is_unique in univ["grp_plan"]:
                if is_single:
                    Ls[t_loc] += Ms[s_loc] @ ks
                else:
                    fields = (Ms[s_loc].reshape(len(s_loc) * m, rs) @ ks).reshape(len(s_loc), m, rt)
                    if is_unique:
                        Ls[t_loc] += fields
                    else:
                        np.add.at(Ls, t_loc, fields)
        L[tgt_nodes] = (Ls.reshape(len(tgt_nodes) * m, rt) @ PtT).reshape(len(tgt_nodes), m, d, q)
    else:
        Mf = np.ascontiguousarray(M.transpose(0, 1, 3, 2)).reshape(nn, m, q * nc)
        Lf = np.zeros((nn, m, q * d))
        cache = op.cache; evictable = plan["evictable"]
        for K, key, a, b, targets, sources, is_single, is_unique in groups:
            if K is None:
                K = cache.get(key)
                if K is not None:
                    op.hits += 1
                    if evictable:
                        cache.move_to_end(key)
                else:
                    K = op.m2l(a, b)
            if is_single:
                Lf[targets] += Mf[sources] @ K.T
            else:
                fields = (Mf[sources].reshape(len(sources) * m, q * nc) @ K.T).reshape(len(sources), m, q * d)
                if is_unique:
                    Lf[targets] += fields
                else:
                    np.add.at(Lf, targets, fields)
        L = np.ascontiguousarray(Lf.reshape(nn, m, q, d).transpose(0, 1, 3, 2))
    for num, children in plan["down"]:
        src = L[num].reshape(m * d, q)
        for cnum, BT in children:
            L[cnum].reshape(m * d, q)[:] += src @ BT
    out_m = np.zeros((m, d, len(op.mesh.x)))
    for num, ids, _, _, tgtT in plan["leaves"]:
        out_m[:, :, ids] += (L[num].reshape(m * d, q) @ tgtT).reshape(m, d, len(ids))
    return np.ascontiguousarray(out_m.transpose(2, 1, 0))


def raw_many(op, t, u):
    """operators.FMM.raw for m right-hand sides at once: t, u of shape (nodes, d, m)."""
    out = _far_many(op, t, u)
    nf = len(op.mesh.x) * op.mesh.dimension; m = u.shape[2]
    near = op.Tnear @ u.reshape(nf, m)
    if t is not None:
        near = near + op.Gnear @ t.reshape(nf, m)
    out += near.reshape(out.shape)
    return out


def apply_many(op, t, u):
    """op.apply(t, u) for many vectors (FMM: far + near + diagonal correction; Dense: matrices)."""
    if hasattr(op, "Gmatrix"):
        nf = u.shape[0] * u.shape[1]
        res = op.Hmatrix @ u.reshape(nf, -1)
        if t is not None:
            res = res + op.Gmatrix @ t.reshape(nf, -1)
        return res.reshape(u.shape)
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
        self._near_exact_precond = False
        self._near_lu = None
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
                op = r["op"]; nf = len(r["mesh"].x) * self.d
                if hasattr(op, "Gmatrix"):
                    # A dense-picked region has no far field: its full matrices ARE its exact near block.
                    blocks.append((csr_matrix(op.Hmatrix), csr_matrix(op.Gmatrix)))
                else:
                    corr = bsr_matrix((op.correction, np.arange(len(op.mesh.x)), np.arange(len(op.mesh.x) + 1)), shape=(nf, nf))
                    blocks.append(((op.Tnear + corr).tocsr(), op.Gnear.tocsr()))
            H = block_diag([h for h, g in blocks], format="csr"); G = block_diag([g for h, g in blocks], format="csr")
            self.near = csc_matrix(H @ self.Cu - G @ self.Ct)
            self.lu = splu(self.near, permc_spec="COLAMD")
            self._near_exact_precond = True
            self._near_lu = self.lu
            self.stats["near_nnz"] = int(self.near.nnz)
        self.stats["factor_s"] = time.perf_counter() - t0

    # --- operator on many unknown vectors -------------------------------------------------------
    def _far_matvec_many(self, Z):
        U = self.Cu @ Z; T = self.Ct @ Z; out = np.zeros_like(Z); a = self.action
        for k, r in enumerate(a.regions):
            op = r["op"]
            if hasattr(op, "Gmatrix"):
                continue
            s = slice(a.offsets[k], a.offsets[k + 1]); nk = len(r["mesh"].x)
            out[s] = _far_many(op, -T[s].reshape(nk, self.d, -1), U[s].reshape(nk, self.d, -1),
                               compress=True).reshape(-1, Z.shape[1])
        self.stats["gmres_matvec_blocks"] += 1
        return out

    def matvec_many(self, Z):
        if self.direct:
            return self.matrix @ Z
        return self.near @ Z + self._far_matvec_many(Z)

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
        """Batched right-preconditioned restarted GMRES (independent Krylov spaces, shared matvecs).

        Tracks per-column effective Arnoldi length and freezes each column individually upon
        convergence or breakdown so early-converged columns are never extended with zero diagonals.
        """
        B = np.asarray(B, float)
        rtol = env("DD_BEM_GMRES_RTOL", 1e-12); restart = env("DD_BEM_GMRES_RESTART", 60, int)
        max_cycles = 20
        m = B.shape[1]; n = self.n
        if m == 0:
            return B.copy()
        bnorm = np.linalg.norm(B, axis=0); bnorm[bnorm == 0] = 1.
        X = self.lu.solve(B)
        R = B - self.matvec_many(X)
        beta = np.linalg.norm(R, axis=0)
        converged = beta <= rtol * bnorm
        stalled = np.zeros(m, dtype=bool)
        can_fast_precond = (getattr(self, "_near_exact_precond", False)
                            and "matvec_many" not in self.__dict__
                            and self.lu is getattr(self, "_near_lu", None))
        total = 0
        for cycle in range(max_cycles):
            active_cycle = np.flatnonzero(~converged & ~stalled)
            if not len(active_cycle):
                break
            m_act = len(active_cycle)
            beta_act = beta[active_cycle]
            bnorm_act = bnorm[active_cycle]
            V = np.zeros((m_act, restart + 1, n))
            Hh = np.zeros((m_act, restart + 1, restart))
            cs = np.zeros((m_act, restart)); sn = np.zeros((m_act, restart))
            g = np.zeros((m_act, restart + 1)); g[:, 0] = beta_act
            V[:, 0, :] = R[:, active_cycle].T / np.where(beta_act > 0, beta_act, 1.)[:, None]
            k_col = np.zeros(m_act, dtype=int)
            frozen = np.zeros(m_act, dtype=bool)
            hit_breakdown = np.zeros(m_act, dtype=bool)
            use_fast_precond = can_fast_precond and cycle == 0
            for k in range(restart):
                live = np.flatnonzero(~frozen)
                if not len(live):
                    break
                Vk = np.ascontiguousarray(V[live, k, :].T)
                Z = self.lu.solve(Vk)
                W = Vk + self._far_matvec_many(Z) if use_fast_precond else self.matvec_many(Z)
                total += 1
                Wt = np.ascontiguousarray(W.T)
                V_sub = V[live, :k + 1, :]
                h1 = np.matmul(V_sub, Wt[:, :, None])[:, :, 0]
                Wt -= np.matmul(h1[:, None, :], V_sub)[:, 0, :]
                h2 = np.matmul(V_sub, Wt[:, :, None])[:, :, 0]
                Wt -= np.matmul(h2[:, None, :], V_sub)[:, 0, :]
                Hh[live, :k + 1, k] = h1 + h2
                hn = np.linalg.norm(Wt, axis=1)
                Hh[live, k + 1, k] = hn
                col_scale = np.linalg.norm(Hh[live, :k + 2, k], axis=1)
                for j in range(k):
                    a = Hh[live, j, k].copy(); b = Hh[live, j + 1, k].copy()
                    Hh[live, j, k] = cs[live, j] * a + sn[live, j] * b
                    Hh[live, j + 1, k] = -sn[live, j] * a + cs[live, j] * b
                a = Hh[live, k, k]; b = Hh[live, k + 1, k]; rr = np.hypot(a, b)
                singular = (~np.isfinite(rr)) | (rr <= 1e-14 * col_scale)
                if np.any(singular):
                    s_idx = live[singular]
                    frozen[s_idx] = True
                    hit_breakdown[s_idx] = True
                valid = ~singular
                if np.any(valid):
                    vl = live[valid]
                    av, bv, rrv = a[valid], b[valid], rr[valid]
                    cs[vl, k] = av / rrv; sn[vl, k] = bv / rrv
                    Hh[vl, k, k] = rrv; Hh[vl, k + 1, k] = 0.
                    gv = g[vl, k].copy()
                    g[vl, k] = cs[vl, k] * gv; g[vl, k + 1] = -sn[vl, k] * gv
                    k_col[vl] = k + 1
                    conv_k = np.abs(g[vl, k + 1]) <= .1 * rtol * bnorm_act[vl]
                    lucky_k = hn[valid] <= 1e-14 * col_scale[valid]
                    done_k = conv_k | lucky_k
                    if np.any(lucky_k):
                        hit_breakdown[vl[lucky_k]] = True
                    if np.any(done_k):
                        frozen[vl[done_k]] = True
                    cont = ~done_k
                    if np.any(cont):
                        V[vl[cont], k + 1, :] = Wt[valid][cont] / hn[valid][cont, None]
            delta = np.zeros((n, m_act))
            updated = np.zeros(m_act, dtype=bool)
            for col in range(m_act):
                kc = int(k_col[col])
                if kc <= 0:
                    continue
                try:
                    y = solve_triangular(Hh[col, :kc, :kc], g[col, :kc], lower=False, check_finite=False)
                except LinAlgError:
                    hit_breakdown[col] = True
                    continue
                if not np.isfinite(y).all():
                    hit_breakdown[col] = True
                    continue
                delta[:, col] = y @ V[col, :kc, :]
                updated[col] = True
            upd_idx = np.flatnonzero(updated)
            if len(upd_idx):
                g_idx = active_cycle[upd_idx]
                prev_beta_upd = beta[g_idx].copy()
                X[:, g_idx] += self.lu.solve(delta[:, upd_idx])
                R[:, g_idx] = B[:, g_idx] - self.matvec_many(X[:, g_idx])
                beta[g_idx] = np.linalg.norm(R[:, g_idx], axis=0)
                converged[g_idx] = beta[g_idx] <= rtol * bnorm[g_idx]
                if not use_fast_precond:
                    no_prog = hit_breakdown[upd_idx] & (~converged[g_idx]) & (beta[g_idx] >= prev_beta_upd)
                    if np.any(no_prog):
                        stalled[g_idx[no_prog]] = True
            if not use_fast_precond and not np.all(updated):
                stalled[active_cycle[~updated]] = True
        res = float(np.max(beta / bnorm))
        st = self.stats; st["gmres_columns"] += m; st["gmres_iterations_max"] = max(st["gmres_iterations_max"], total)
        st["gmres_true_residual_max"] = max(st["gmres_true_residual_max"], res)
        if not res <= max(10 * rtol, 1e-10):
            raise RuntimeError(f"Batched GMRES did not reach the tolerance (true relative residual {res:.3e}).")
        return X

    def _jump_rhs(self, directions):
        a = self.action; count = len(self.c.pairs)
        rhs = np.zeros((self.n, count))
        by_region = {}
        for col, (ra, i, rb, j) in enumerate(self.c.pairs):
            by_region.setdefault(ra, []).append((col, i))
        for k, items in by_region.items():
            op = a.regions[k]["op"]; nk = len(a.regions[k]["mesh"].x); s = slice(a.offsets[k], a.offsets[k + 1])
            if hasattr(op, "Gmatrix"):
                for col, i in items:
                    rhs[s, col] = op.Hmatrix[:, self.d * i:self.d * (i + 1)] @ directions[col]
                continue
            block = env("DD_BEM_BLOCK", 32, int)
            for b0 in range(0, len(items), block):
                part = items[b0:b0 + block]
                U = np.zeros((nk, self.d, len(part)))
                for m_, (col, i) in enumerate(part):
                    U[i, :, m_] = directions[col]
                Hu = apply_many(op, None, U).reshape(-1, len(part))
                rhs[s, [col for col, i in part]] = Hu
        return rhs

    def solve_bonded_and_jump(self, rhs_bonded, directions):
        """Solve the bonded state and one set of jump responses in one batched solve."""
        rhs_jump = self._jump_rhs(directions)
        B = np.column_stack([rhs_bonded, -rhs_jump])
        X = self.solve(B)
        key = np.asarray(directions, float).tobytes()
        self.__dict__.setdefault("_jump_cache", {})[key] = X[:, 1:].copy()
        return X[:, 0], X[:, 1:]

    def jump_response(self, directions):
        """Solution response to a unit nodal displacement jump along ``directions`` (one per pair).
        Cached per direction set: every OpeningInterface built on the same closed problem reuses it."""
        key = np.asarray(directions, float).tobytes()
        cache = self.__dict__.setdefault("_jump_cache", {})
        if key not in cache:
            cache[key] = self._jump_response(directions)
        return cache[key].copy()

    def _jump_response(self, directions):
        return self.solve(-self._jump_rhs(directions))
