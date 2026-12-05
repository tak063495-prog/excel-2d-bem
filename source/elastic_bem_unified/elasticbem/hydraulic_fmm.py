"""Chebyshev multipoles for hydraulic single/double layers at interior targets."""

import numpy as np

from .source_tree import SourceTargetPlan
from .tree import Chebyshev
from .seepage import _kernel


def _action(op, delta, monopole, dipole, gradient):
    """Sum source charges and normal-weighted dipoles; delta is source minus target."""
    r = np.linalg.norm(delta, axis=-1)
    u = delta / r[..., None]
    value, derivative = _kernel(op.d, r, op.length, op.shift)
    normal = np.einsum("tsd,sd->ts", u, dipole)
    field = value @ monopole + np.sum(derivative * normal, axis=1)
    if not gradient:
        return field[:, None]
    radial = op.shift**2 * value - op.d * derivative / r
    grad = -np.einsum("ts,tsd->td", derivative * monopole + radial * normal, u)
    grad -= (derivative / r) @ dipole
    return np.column_stack((field, grad))


def boundary_action(
    op, targets, head, flux_over_k, *, gradient=True, p=None, leaf=8, theta=0.28
):
    """Return D h + S(j/k), optionally followed by its spatial derivatives."""
    mesh, d = op.mesh, op.d

    def charges(panel, params, weights, shape):
        y, jac, n = mesh.geometry(panel, params)
        ids = op.panel(panel)
        area = weights * jac
        return (
            y,
            area * (shape @ flux_over_k[ids]),
            (area * (shape @ head[ids]))[:, None] * n,
        )

    def panel_data(e, params, weights, shape):
        y, charge, dipole = charges(e, params, weights, shape)
        return y, np.column_stack((charge, dipole))

    def action(delta, m):
        return _action(op, delta, m[:, 0], m[:, 1:], gradient)

    return _sweep(
        mesh,
        targets,
        panel_data,
        action,
        1 + d,
        1 + d if gradient else 1,
        p,
        leaf,
        theta,
    )


def _sweep(
    mesh,
    targets,
    panel_data,
    action,
    inputs,
    outputs,
    p,
    leaf,
    theta,
    order=None,
    collocate=False,
):
    d = mesh.dimension
    bounds = mesh.v[:: mesh.nfield]
    plan = SourceTargetPlan(targets, bounds.mean(axis=1), bounds, leaf, theta)
    ch = Chebyshev((8 if d == 2 else 5) if p is None else p, d)
    moments = np.zeros((len(plan.source_nodes), ch.q, inputs))
    local = np.zeros((len(plan.target_nodes), ch.q, outputs))
    result = np.zeros((len(targets), local.shape[-1]))
    s, w = mesh.regular_rule(order)
    basis = mesh.shape(s)
    quad = [panel_data(e, s, w, basis) for e in range(mesh.ne)]
    if plan.far:
        for node in plan.source_leaves:
            for e in node.ids:
                y, density = quad[e]
                B = ch.basis(y - plan.origin, node.center, node.half)
                moments[node.number] += B.T @ density
        for node in reversed(plan.source_nodes):
            for child in node.children:
                B = ch.basis(
                    child.center - node.center + child.half * ch.grid,
                    np.zeros(d),
                    node.half,
                )
                moments[node.number] += B.T @ moments[child.number]
        for a, b in plan.far:
            delta = (
                (b.center - a.center)
                + b.half * ch.grid[None, :, :]
                - a.half * ch.grid[:, None, :]
            )
            m = moments[b.number]
            local[a.number] += action(delta, m)
        for node in plan.target_nodes:
            for child in node.children:
                B = ch.basis(
                    child.center - node.center + child.half * ch.grid,
                    np.zeros(d),
                    node.half,
                )
                local[child.number] += B @ local[node.number]
        for node in plan.target_leaves:
            result[node.ids] = (
                ch.basis(plan.targets[node.ids], node.center, node.half)
                @ local[node.number]
            )

    for a, b in plan.near:
        for e in b.ids:
            y, density = quad[e]
            x = targets[a.ids]
            gap = np.maximum(np.maximum(bounds[e, 0] - x, x - bounds[e, 1]), 0.0)
            regular = np.linalg.norm(gap, axis=1) > 0.2 * mesh.element_length[e]
            if np.any(regular):
                result[a.ids[regular]] += action(
                    y[None, :, :] - x[regular, None, :], density
                )
            for i in a.ids[~regular]:
                if collocate and i // mesh.nfield == e:
                    from .rules import gauss01

                    z = mesh.param_nodes[i % mesh.nfield, 0]
                    g, w = gauss01(order)
                    ext = np.array([-1 - z, 1 - z])
                    ss = (z + ext[:, None] * g**3).reshape(-1, 1)
                    ww = (abs(ext[:, None]) * 3 * g**2 * w).ravel()
                else:
                    ss, ww = mesh.integration_rule(
                        e, targets[i], order=order, level=max(2, mesh.boundary_de_level)
                    )
                _, density_near = panel_data(e, ss, ww, mesh.shape(ss))
                delta = mesh.separation(e, ss, targets[i])
                result[i] += action(delta[None, :, :], density_near)[0]
    return result, plan.stats()


def biot_boundary_action(
    step,
    targets,
    *,
    p=None,
    leaf=4,
    theta=0.28,
    state=None,
    loads=None,
    normal_load=0.0,
    collocate=False,
):
    """P17 2D/3D G*load - D*state boundary potential (volume added by caller)."""
    from .biot_kernel import biot_batch

    mesh = step.mesh.recentered()
    kernel = step.kernel
    d = kernel.dimension
    if mesh.dimension != d or (collocate and d != 2):
        raise ValueError(
            "Matching geometry and kernel required; Biot collocation supports plane strain"
        )
    state = step.state if state is None else state
    loads = step.loads if loads is None else loads

    def panel_data(e, params, weights, basis):
        y, j, n = mesh.geometry(e, params)
        ids = slice(e * mesh.nfield, (e + 1) * mesh.nfield)
        load = basis @ loads[ids]
        load[:, :d] += normal_load * n
        u = basis @ state[ids]
        dipole = u[:, :, None] * n[:, None, :]
        return y, (weights * j)[:, None] * np.column_stack(
            (load, dipole.reshape(-1, d * (d + 1)))
        )

    def action(delta, m):
        G, grad = biot_batch(kernel, -delta)
        # D uses the source gradient, the negative receiver gradient.
        D = m[:, d + 1 :].reshape(-1, d + 1, d)
        u = D[:, :d, :]
        value = np.einsum("tsab,sb->ta", G, m[:, : d + 1])
        value += kernel.shear * np.einsum(
            "tsaij,sij->ta", grad[:, :, :, :d, :], u + u.transpose(0, 2, 1)
        )
        tr = np.trace(u, axis1=1, axis2=2)
        value += kernel.lame * np.einsum("tsaii,s->ta", grad[:, :, :, :d, :], tr)
        value -= kernel.alpha / kernel.dt * np.einsum("tsa,s->ta", G[:, :, :, d], tr)
        value += kernel.mobility * np.einsum(
            "tsaj,sj->ta", grad[:, :, :, d, :], D[:, d, :]
        )
        return value

    return _sweep(
        mesh,
        targets - step.mesh.vertices[0],
        panel_data,
        action,
        (d + 1) ** 2,
        d + 1,
        (7 if d == 2 else 5) if p is None else p,
        leaf,
        theta,
        step.order,
        collocate=collocate,
    )


def solve_boundary(
    ops, interfaces, axis, gamma_w, sources, references, gradients, gauge
):
    """Mixed collocation with shared interface heads/opposite fluxes and component gauges."""
    from scipy.sparse.linalg import LinearOperator, gmres
    from .seepage import SeepageResult, _finite_vector, _match_interface, _cell_integral

    offsets = np.r_[0, np.cumsum([len(op.mesh.x) for op in ops])]
    count = offsets[-1]
    h0, j0 = np.zeros(count), np.zeros(count)
    # An index of -1 selects the appended zero in traces().
    hi, ji = np.full(count, -1), np.full(count, -1)
    sign = np.ones(count)
    assigned = set()
    neighbors = [set() for op in ops]
    anchored = {r for r, op in enumerate(ops) if op.shift}
    pairs = []

    def take(r, e):
        if not 0 <= r < len(ops) or not 0 <= e < ops[r].mesh.ne or (r, e) in assigned:
            raise ValueError("Invalid or duplicate hydraulic panel")
        assigned.add((r, e))
        sl = ops[r].panel(e)
        return offsets[r] + np.arange(sl.start, sl.stop)

    for r, op in enumerate(ops):
        for e, (kind, value) in op.region.boundary.items():
            ids = take(r, e)
            xyz = op.region.mesh.x[op.panel(e)]
            vals = _finite_vector(
                value(xyz) if callable(value) else np.full(len(ids), value), len(ids)
            )
            if kind in ("head", "pressure"):
                h0[ids] = vals / gamma_w + xyz @ axis if kind == "pressure" else vals
                ji[ids] = ids
                anchored.add(r)
            elif kind == "flux":
                j0[ids] = vals
                hi[ids] = ids
            else:
                raise ValueError("Expected head, pressure or outward flux")
    for link in interfaces:
        a, e = link.first
        b, f = link.second
        if a == b:
            raise ValueError("Interface requires distinct regions")
        ia, ib = take(a, e), take(b, f)
        if len(ia) != len(ib):
            raise ValueError("Interface element orders must match")
        ib = _match_interface(ops, a, e, b, f, ia, ib)
        hi[ia] = hi[ib] = ia
        ji[ia] = ji[ib] = ib
        sign[ib] = -1.0
        pairs.append((ia, ib))
        neighbors[a].add(b)
        neighbors[b].add(a)
    if len(assigned) != sum(op.mesh.ne for op in ops):
        raise ValueError("Every hydraulic panel needs a BC or interface")
    areas = np.concatenate([op.area for op in ops])
    gauges = []
    pending = set(range(len(ops)))
    while pending:
        component = [pending.pop()]
        for r in component:
            extra = pending & neighbors[r]
            component.extend(extra)
            pending -= extra
        if not anchored.intersection(component):
            ids = np.concatenate(
                [np.arange(offsets[r], offsets[r + 1]) for r in component]
            )
            supply = [
                _cell_integral(cell, source)
                for r in component
                for cell, source in sources[r]
            ]
            outward = areas[ids] * j0[ids]
            if abs(sum(outward) - sum(supply)) > 1e-12 + 1e-10 * (
                sum(abs(outward)) + sum(map(abs, supply))
            ):
                raise ValueError("Incompatible pure-Neumann boundary flux")
            gauges.append((ids, areas[ids] / sum(areas[ids])))
    slices = [slice(offsets[r], offsets[r + 1]) for r in range(len(ops))]
    layers = [HydraulicCollocation(op) for op in ops]

    def apply(h, j):
        return np.concatenate(
            [layer.apply(h[sl], j[sl]) for layer, sl in zip(layers, slices)]
        )

    hr, jr = map(
        np.concatenate,
        zip(
            *(
                op.reference_traces(ref, grad)
                for op, ref, grad in zip(ops, references, gradients)
            )
        ),
    )
    source = np.concatenate(
        [op.source_action(op.mesh.x, src) for op, src in zip(ops, sources)]
    )
    rhs = source - apply(h0 - hr, j0 - jr)
    for ids, w in gauges:
        rhs[ids] += gauge - w @ h0[ids]

    def traces(x):
        ext = np.r_[x, 0.0]
        return ext[hi], sign * ext[ji]

    def mv(x):
        h, j = traces(x)
        value = apply(h, j)
        for ids, w in gauges:
            value[ids] += w @ h[ids]
        return value

    operator = LinearOperator((count, count), matvec=mv, dtype=float)
    unknown, info = gmres(
        operator, rhs, rtol=1e-11, atol=1e-13, restart=min(80, count), maxiter=100
    )
    if info:
        raise RuntimeError(f"Hydraulic FMM GMRES failed ({info})")
    h, j = traces(unknown)
    h += h0
    j += j0
    residual = 0.0
    for op, sl in zip(ops, slices):
        # Stream reference rows independently of tree admissibility and moments.
        # Use the same normalisation across the complete regional equation.
        defect, scale = 0.0, 1.0
        for first in range(0, len(op.mesh.x), 16):
            batch = slice(first, first + 16)
            D, S = op._assemble_rows(op.mesh.x[batch], True, False, first_index=first)
            dh, dj = D @ (h[sl] - hr[sl]), S @ (j[sl] - jr[sl]) / op.k
            src = source[sl][batch]
            err = float(np.max(abs(dh + dj - src)))
            if not np.isfinite(err):
                raise RuntimeError("Nonfinite independent hydraulic residual")
            defect = max(defect, err)
            scale = max(scale, np.max(abs(dh)), np.max(abs(dj)), np.max(abs(src)))
        residual = max(residual, defect / scale)
    for ids, w in gauges:
        residual = max(residual, abs(w @ h[ids] - gauge) / max(1.0, abs(gauge)))
    if residual > 1e-8:
        raise RuntimeError(f"Independent hydraulic residual exceeds 1e-8: {residual:g}")
    return SeepageResult(
        tuple(h[sl] for sl in slices),
        tuple(j[sl] for sl in slices),
        residual,
        tuple(float(op.area @ j[sl]) for op, sl in zip(ops, slices)),
        tuple(float(areas[a] @ j[a] + areas[b] @ j[b]) for a, b in pairs),
        ops,
        sources,
        axis,
        gamma_w,
        references,
        gradients,
    )


class HydraulicCollocation:
    """Fixed-geometry FMM matvec for scalar collocation; all caches belong to this solve."""

    def __init__(self, op, leaf=4, p=None, theta=0.28, cache_bytes=64 * 1024**2):
        from scipy.sparse import coo_matrix
        from .seepage import _laplace

        self.op = op
        mesh = op.mesh
        d = op.d
        bounds = mesh.v[:: mesh.nfield]
        plan = self.plan = SourceTargetPlan(
            mesh.x, bounds.mean(axis=1), bounds, leaf, theta
        )
        ch = self.ch = Chebyshev(p or (8 if d == 2 else 5), d)
        self.m2m, self.l2l, self.leaves, self.targets = [], [], [], []
        self.translations = {}
        self.cache_bytes = 0
        self.cache_limit = cache_bytes
        param, weights = mesh.regular_rule()

        def quad(e, s, w):
            y, j, n = mesh.geometry(e, s)
            return y, n, (w * j)[:, None] * mesh.shape(s)

        regular = [quad(e, param, weights) for e in range(mesh.ne)]
        if plan.far:
            for node in plan.source_leaves:
                ids = np.concatenate(
                    [
                        np.arange(e * mesh.nfield, (e + 1) * mesh.nfield)
                        for e in node.ids
                    ]
                )
                charges = []
                for e in node.ids:
                    y, n, W = regular[e]
                    basis = ch.basis(y - plan.origin, node.center, node.half)
                    charges.append(
                        np.stack(
                            [basis.T @ W]
                            + [basis.T @ (W * n[:, i, None]) for i in range(d)],
                            axis=1,
                        )
                    )
                self.leaves.append((node.number, ids, np.concatenate(charges, axis=2)))
            for nodes, links in (
                (reversed(plan.source_nodes), self.m2m),
                (plan.target_nodes, self.l2l),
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
        rows, cols, ds, ss = [], [], [], []
        # Laplace principal-value row sum supplies the jump for both kernels.
        self.jump = np.zeros(len(mesh.x))
        for a, b in plan.near:
            for i in a.ids:
                x = mesh.x[i]
                for e in b.ids:
                    own = i // mesh.nfield == e
                    gap = np.maximum(
                        np.maximum(bounds[e, 0] - x, x - bounds[e, 1]), 0.0
                    )
                    if not own and np.linalg.norm(gap) > 0.2 * mesh.element_length[e]:
                        y, n, W = regular[e]
                        delta = y - x
                    else:
                        at = mesh.param_nodes[i % mesh.nfield] if own else None
                        s, w = mesh.integration_rule(
                            e, x, self_param=at, level=max(2, mesh.boundary_de_level)
                        )
                        _, n, W = quad(e, s, w)
                        delta = mesh.separation(e, s, x, self_param=at)
                    r = np.linalg.norm(delta, axis=1)
                    cosine = np.einsum("ij,ij->i", delta, n) / r
                    if own and mesh.planar[e]:
                        cosine.fill(0)
                    val, der = _kernel(d, r, op.length, op.shift)
                    self.jump[i] += np.sum((_laplace(d, r, op.length)[1] * cosine) @ W)
                    rows.extend([i] * mesh.nfield)
                    cols.extend(range(e * mesh.nfield, (e + 1) * mesh.nfield))
                    ds.extend((der * cosine) @ W)
                    ss.extend(val @ W)
        shape = (len(mesh.x), len(mesh.x))
        self.double = coo_matrix((ds, (rows, cols)), shape=shape).tocsr()
        self.single = coo_matrix((ss, (rows, cols)), shape=shape).tocsr()
        self.jump += self._far(np.ones(len(mesh.x)), np.zeros(len(mesh.x)), 0.0)

    def _far(self, h, j, shift):
        plan, ch = self.plan, self.ch
        result = np.zeros(len(h))
        if not plan.far:
            return result
        d = self.op.d
        M = np.zeros((len(plan.source_nodes), ch.q, 1 + d))
        L = np.zeros((len(plan.target_nodes), ch.q))
        for node, ids, P in self.leaves:
            M[node, :, 0] = P[:, 0, :] @ j[ids]
            M[node, :, 1:] = np.einsum("qdi,i->qd", P[:, 1:, :], h[ids])
        for a, b, B in self.m2m:
            M[a] += B.T @ M[b]
        for a, b in plan.far:
            key = (shift, plan.key(a, b))
            K = self.translations.get(key)
            if K is None:
                delta = (
                    (b.center - a.center)
                    + b.half * ch.grid[None, :, :]
                    - a.half * ch.grid[:, None, :]
                )
                r = np.linalg.norm(delta, axis=2)
                val, der = _kernel(d, r, self.op.length, shift)
                K = np.concatenate(
                    (val[:, :, None], (der / r)[:, :, None] * delta), axis=2
                ).reshape(ch.q, -1)
                if self.cache_bytes + K.nbytes <= self.cache_limit:
                    self.translations[key] = K
                    self.cache_bytes += K.nbytes
            L[a.number] += K @ M[b.number].ravel()
        for a, b, B in self.l2l:
            L[b] += B @ L[a]
        for node, ids, B in self.targets:
            result[ids] = B @ L[node]
        return result

    def apply(self, h, j):
        """Double layer times head plus single layer times outward flux divided by k."""
        scaled = j / self.op.k
        return (
            self.double @ h
            + self.single @ scaled
            + self._far(h, scaled, self.op.shift)
            - self.jump * h
        )


def solve_biot(step, mask, data, plate):
    """Plane-strain mixed-trace GMRES with direct histories and independent row audit."""
    from scipy.sparse.linalg import LinearOperator, gmres

    x = step.mesh.x
    zero = np.zeros_like(data)

    def layer(u, f, normal_load=0.0):
        return biot_boundary_action(
            step, x, state=u, loads=f, normal_load=normal_load, collocate=True
        )[0]

    rhs, unit = map(np.asarray, zip(*(step._volume(pt) for pt in x)))
    correction = np.zeros((len(x), 3, 3))
    for j in range(3):
        const = zero.copy()
        const[:, j] = 1.0
        correction[:, :, j] = layer(const, zero, -step.kernel.alpha if j == 2 else 0.0)
    correction[:, :, 2] += unit

    def apply(u, f):
        return np.einsum("nij,nj->ni", correction, u) - layer(u, f)

    hu = np.where(mask, data, 0.0)
    hf = np.where(mask, 0.0, data)
    rhs_vector = (rhs - apply(hu, hf)).ravel()
    if plate is not None:
        rhs_vector = np.r_[rhs_vector, plate.resultant]

    def unpack(v):
        fields = v[: data.size].reshape(data.shape)
        u = np.where(mask, 0.0, fields)
        f = np.where(mask, fields, 0.0)
        if plate is not None:
            u[plate.weights != 0, plate.axis] += v[-1]
        return u, f

    def mv(v):
        u, f = unpack(v)
        y = apply(u, f).ravel()
        if plate is not None:
            y = np.r_[y, plate.weights @ f[:, plate.axis]]
        return y

    size = len(rhs_vector)
    operator = LinearOperator((size, size), matvec=mv, dtype=float)
    sol, info = gmres(
        operator, rhs_vector, rtol=1e-12, atol=1e-14, restart=min(size, 160), maxiter=20
    )
    if info:
        raise RuntimeError(f"Biot FMM GMRES failed ({info})")
    u, f = unpack(sol)
    u += hu
    f += hf
    # Direct BIE rows include independent near/self, jump and volume terms.
    sums = np.zeros(4)
    for i, pt in enumerate(x):
        H, G, r = step._representation(pt, i)
        hu_i, hf_i = H @ u.ravel(), G @ f.ravel()
        sums += [np.linalg.norm(v) ** 2 for v in (hu_i - hf_i - r, hu_i, hf_i, r)]
    residual = np.sqrt(sums[0]) / max(1e-12, np.sqrt(sums[1:]).max())
    if plate is not None:
        residual = max(
            residual,
            abs(plate.weights @ f[:, plate.axis] - plate.resultant)
            / max(1.0, abs(plate.resultant)),
        )
    if not np.isfinite(residual) or residual > 1e-8:
        raise RuntimeError(
            f"Independent Biot boundary residual exceeds 1e-8: {residual:g}"
        )
    return u, f, residual
