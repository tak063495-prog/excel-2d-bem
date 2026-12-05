"""Direct mixed-boundary Biot BIE for homogeneous 2D plane-strain and 3D BE steps."""

import numpy as np
from .biot_kernel import BiotKernel, biot_batch
from .rules import gauss01
from .gravity import measure
from .seepage import _unit_vertical, _finite_vector, _solve


class BiotDomainStep:
    """Solve boundary displacement/pressure and total traction/pressure-driven flux.

    Reuse the split BEM region, support partitions, gravity and accepted affine
    histories. Each plastic support carries a constant symmetric eigenstress.
    fmm_projection_mib limits stored projected far blocks for this step;
    other solver data and temporary arrays also contribute to peak RSS.
    """

    def __init__(
        self,
        model,
        old,
        sources,
        dt,
        *,
        eigenstress=None,
        order=20,
        backend="dense",
        fmm_projection_mib=32
    ):
        if len(model.regions) != 1 or model.interfaces:
            raise ValueError(
                "Direct Biot collocation currently requires one homogeneous region"
            )
        if not isinstance(order, int) or not 6 <= order <= 64 or len(sources) != 1:
            raise ValueError(
                "Specify one regional source and a quadrature order from 6 to 64"
            )
        hydraulic = model.regions[0]
        region = model.mechanics.actions.regions[0]
        if not region["assigned"].all() or set(hydraulic.boundary) != set(
            range(hydraulic.mesh.ne)
        ):
            raise ValueError(
                "A complete standard displacement/traction and hydraulic boundary is required"
            )
        from .poroelastic import OneWayElasticity, LoadControlledPlate

        if not isinstance(model.mechanics, (OneWayElasticity, LoadControlledPlate)):
            raise ValueError("Use ordinary mixed mechanical boundary conditions")
        mat = region["mat"]
        d = hydraulic.mesh.dimension
        if d == 2 and mat.state != "plane_strain":
            raise ValueError("Plane strain required")
        self.mesh = hydraulic.mesh
        self.kernel = BiotKernel(
            d,
            mat.mu,
            mat.lam,
            model.alpha[0],
            model.storage[0],
            hydraulic.conductivity / model.gamma_w,
            dt,
        )
        self.body = mat.body_force
        self.order = order
        self.source = sources[0]
        self.cells = model.cells[0]
        if eigenstress is None:
            eigenstress = np.zeros((len(self.cells), 3, 3))
        self.plastic = np.asarray(eigenstress, float)
        if (
            self.plastic.shape != (len(self.cells), 3, 3)
            or not np.isfinite(self.plastic).all()
            or not np.allclose(self.plastic, self.plastic.transpose(0, 2, 1))
        ):
            raise ValueError("One symmetric eigenstress tensor per support required")
        p = _finite_vector(old.pressure, model.n).reshape(-1, d + 1)
        e = _finite_vector(old.volume_strain, model.n).reshape(-1, d + 1)
        if abs(
            sum(cell.cell.measure for cell in self.cells) - measure(self.mesh)
        ) > 1e-10 * measure(self.mesh):
            raise ValueError("History supports must cover the entire hydraulic region")
        self.history = [
            cell.interpolate(self.kernel.history_source(pv, ev))
            for cell, pv, ev in zip(self.cells, p, e)
        ]
        vertical = _unit_vertical(d, model.vertical)
        mesh = self.mesh
        n = len(mesh.x)
        mask = np.zeros((n, d + 1), bool)
        data = np.zeros((n, d + 1))
        mask[:, :d] = region["mask"]
        data[:, :d] = region["values"]
        for panel, (kind, value) in hydraulic.boundary.items():
            ids = slice(panel * mesh.nfield, (panel + 1) * mesh.nfield)
            xyz = mesh.x[ids]
            v = value(xyz) if callable(value) else value
            if kind in ("head", "pressure"):
                mask[ids, d] = True
                data[ids, d] = (
                    (v - xyz @ vertical) * model.gamma_w if kind == "head" else v
                )
            elif kind == "flux":
                data[ids, d] = -v - hydraulic.conductivity * (
                    mesh.normal[ids] @ vertical
                )
            else:
                raise ValueError("Unknown hydraulic boundary condition")
        if backend == "fmm":
            from .hydraulic_fmm import solve_biot

            plate = (
                model.mechanics
                if isinstance(model.mechanics, LoadControlledPlate)
                else None
            )
            self.state, self.loads, self.residual = solve_biot(
                self, mask, data, plate, fmm_projection_mib
            )
            return
        if backend not in ("dense", "auto"):
            raise ValueError("Unknown Biot boundary backend")
        rows = [self._representation(x, i) for i, x in enumerate(mesh.x)]
        H = np.vstack([r[0] for r in rows])
        G = np.vstack([r[1] for r in rows])
        rhs = np.concatenate([r[2] for r in rows])
        m = mask.ravel()
        known = data.ravel()
        matrix = np.where(m, -G, H)
        right = rhs - np.where(m, H, -G) @ known
        plate = (
            model.mechanics
            if isinstance(model.mechanics, LoadControlledPlate)
            else None
        )
        if plate is not None:
            # The plate has one common travel and one prescribed total reaction.
            weights = np.zeros_like(data)
            weights[:, plate.axis] = plate.weights
            selected = np.flatnonzero(weights.ravel())
            extended = np.block(
                [
                    [matrix, H[:, selected].sum(axis=1)[:, None]],
                    [weights.reshape(1, -1), np.zeros((1, 1))],
                ]
            )
            result = _solve(extended, np.r_[right, plate.resultant])
            unknown = result[:-1]
            known = known.copy()
            known[selected] += result[-1]
        else:
            unknown = _solve(matrix, right)
        self.state = np.where(m, known, unknown).reshape(n, d + 1)
        self.loads = np.where(m, unknown, known).reshape(n, d + 1)
        balance = H @ self.state.ravel() - G @ self.loads.ravel() - rhs
        self.residual = np.linalg.norm(balance) / max(
            1e-12,
            np.linalg.norm(rhs),
            np.linalg.norm(H @ self.state.ravel()),
            np.linalg.norm(G @ self.loads.ravel()),
        )
        if not np.isfinite(self.residual) or self.residual > 1e-8:
            raise RuntimeError("Rejected direct Biot boundary residual")

    def _volume(self, x):
        d = self.kernel.dimension
        rhs = np.zeros(d + 1)
        unit_pressure = np.zeros(d + 1)
        g, w = gauss01(self.order)
        # Cubic radial map resolves logarithmic and weakly singular kernels.
        t = g**3
        rw = 3 * g**2 * w * t ** (d - 1)
        for support, history, P in zip(self.cells, self.history, self.plastic):
            cell = support.cell
            offsets = x - cell.vertices[0]
            inside = (
                np.max(cell.equations[:, :-1] @ offsets + cell.equations[:, -1])
                <= 1e-13 * cell.scale
            )
            pole = x if inside else cell.center
            mesh = cell.mesh
            for face in range(mesh.ne):
                s, sw = mesh.regular_rule(self.order)
                y, j, n = mesh.geometry(face, s)
                rays = y - pole
                heights = np.sum(rays * n, axis=1)
                active = abs(heights) >= 1e-14 * cell.scale
                rays = rays[active]
                areas = (sw * j * heights)[active]
                for start in range(0, len(rays), 32):
                    ray = t[None, :, None] * rays[start : start + 32, None, :]
                    pts = (pole + ray).reshape(-1, d)
                    source = self.source(pts) if callable(self.source) else self.source
                    forcing = history(pts) + source
                    G, grad = biot_batch(self.kernel, ((x - pole) - ray).reshape(-1, d))
                    weights = (areas[start : start + 32, None] * rw).ravel()
                    rhs += weights @ (
                        G[:, :, :d] @ self.body
                        + G[:, :, d] * forcing[:, None]
                        - np.einsum("qaij,ij->qa", grad[:, :, :d, :], P[:d, :d])
                    )
                    unit_pressure += (
                        weights @ G[:, :, d] * (self.kernel.storage / self.kernel.dt)
                    )
        return rhs, unit_pressure

    def _regular_geometry(self):
        mesh = self.mesh
        s, w = mesh.regular_rule(self.order)
        shape = mesh.shape(s)
        local = mesh.curves - mesh.curves[:, :1]
        from .meshes import geom_line, geom_tri

        shape_geometry = (geom_line if mesh.dimension == 2 else geom_tri)(
            s, mesh.order
        )[0]
        offset = shape_geometry @ local
        geometry = [mesh.geometry(e, s)[1:] for e in range(mesh.ne)]
        area = w * np.array([j for j, _ in geometry])
        return offset, np.array([norm for _, norm in geometry]), area, shape

    def _representation(self, x, index=None, regular=None):
        mesh = self.mesh
        from .biot_collocation import coefficients, quadrature

        d = mesh.dimension
        n = d + 1
        H = np.zeros((n, len(mesh.x), n))
        G = np.zeros_like(H)
        rhs, constant = self._volume(x)
        panels = np.arange(mesh.ne)
        if regular is not None:
            # The conservative panel envelope gives a lower bound on distance.
            # All uncertified and self panels retain their adaptive quadrature.
            bounds = mesh.v[:: mesh.nfield]
            gap = np.maximum(np.maximum(bounds[:, 0] - x, x - bounds[:, 1]), 0)
            safe = np.linalg.norm(gap, axis=1) > 0.2 * mesh.element_length
            if index is not None:
                safe[index // mesh.nfield] = False
            offset, norm, area, shape = regular
            regular_ids = panels[safe]
            chunk = max(1, 2048 // len(shape))
            for batch in range(0, len(regular_ids), chunk):
                group = regular_ids[batch : batch + chunk]
                delta = (x - mesh.curves[group, 0])[:, None, :] - offset[group]
                single, der = coefficients(self.kernel, delta)
                double = -np.einsum("eqabj,eqj->eqab", der, norm[group])
                W = area[group, :, None] * shape
                ids = (group[:, None] * mesh.nfield + np.arange(mesh.nfield)).ravel()
                G[:, ids, :] = np.einsum("eqi,eqab->aeib", W, single).reshape(n, -1, n)
                H[:, ids, :] = np.einsum("eqi,eqab->aeib", W, double).reshape(n, -1, n)
                if index is not None:
                    H[:, index, :] -= np.einsum("eq,eqab->ab", area[group], double)
                    constant -= self.kernel.alpha * np.einsum(
                        "eq,eqaj,eqj->a", area[group], single[:, :, :, :d], norm[group]
                    )
            panels = panels[~safe]
        for panel in panels:
            ids = slice(panel * mesh.nfield, (panel + 1) * mesh.nfield)
            s, w = quadrature(mesh, panel, x, index, self.order)
            _, j, norm = mesh.geometry(panel, s)
            single, der = coefficients(self.kernel, -mesh.separation(panel, s, x))
            double = -np.einsum("qabj,qj->qab", der, norm)
            area = w * j
            W = area[:, None] * mesh.shape(s)
            G[:, ids, :] = np.einsum("qi,qab->aib", W, single)
            H[:, ids, :] += np.einsum("qi,qab->aib", W, double)
            if index is not None:
                H[:, index, :] -= np.einsum("q,qab->ab", area, double)
                constant -= self.kernel.alpha * np.einsum(
                    "q,qaj,qj->a", area, single[:, :, :d], norm
                )
        if index is not None:
            H[:, index, d] += constant
        return H.reshape(n, -1), G.reshape(n, -1), rhs

    def evaluate(self, points, *, backend="dense"):
        points = np.asarray(points, float).reshape(-1, self.mesh.dimension)
        if backend not in ("dense", "fmm", "auto"):
            raise ValueError("Expected dense, fmm or auto Biot backend")
        values = []
        for x in points:
            local = self.mesh.recentered()
            pos = x - self.mesh.vertices[0]
            if (
                not local.inside(pos)
                or min(local.closest(i, pos)[1] for i in range(local.ne))
                < 1e-12 * local.scale
            ):
                raise ValueError("Interior observation point required")
            if backend == "fmm":
                values.append(self._volume(x)[0])
                continue
            H, G, rhs = self._representation(x)
            values.append(rhs + G @ self.loads.ravel() - H @ self.state.ravel())
        if backend == "fmm" and len(points):
            from .hydraulic_fmm import biot_boundary_action

            layer, _ = biot_boundary_action(self, points)
            return np.asarray(values) + layer
        return np.asarray(values)

    def hydro_state(self, *, backend="dense"):
        """Sample pressure and displacement divergence on the affine history DOFs."""
        from .hydro_bem import HydroState

        pressures, strains = [], []
        for support in self.cells:
            nodes = support.points
            # Keep both differentiation probes strictly inside this support.
            offsets = nodes - support.cell.vertices[0]
            planes = support.cell.equations
            clearance = np.min(-(offsets @ planes[:, :-1].T + planes[:, -1]))
            h = min(1e-4 * support.cell.scale, 0.1 * clearance)
            if h <= np.max(np.spacing(np.abs(nodes))):
                raise ValueError(
                    "Insufficient coordinate precision for the history gradient"
                )
            pressures.extend(self.evaluate(nodes, backend=backend)[:, -1])
            divergence = np.zeros(len(nodes))
            for axis, delta in enumerate(h * np.eye(self.mesh.dimension)):
                pair = self.evaluate(
                    np.vstack([nodes + delta, nodes - delta]), backend=backend
                )
                plus, minus = np.split(pair[:, axis], 2)
                divergence += (plus - minus) / (2 * h)
            strains.extend(divergence)
        return HydroState(tuple(pressures), tuple(strains))
