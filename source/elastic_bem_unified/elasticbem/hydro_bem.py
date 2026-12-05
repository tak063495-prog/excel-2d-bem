"""Fixed-stress and monolithic coupling of the dense Python BEM operators."""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import lu_solve, qr

from .coupled_elimination import factor
from .poroelastic import FluidHistoryCell, PressureCell, backward_euler_seepage
from .plastic_support import validate_supports
from .seepage import (
    MASS_QUADRATURE_ORDER, HydraulicQuadratureCache, AffineFluidField,
    _cell_integral, _finite_vector, _solve,
)


class _AffineCell:
    def __init__(self, cell):
        self.cell = cell
        offsets = cell.vertices - cell.center
        _, _, pivots = qr(offsets.T, pivoting=True)
        self.points = np.vstack([cell.center, cell.center + 0.35 * offsets[pivots[:cell.dimension]]])
        self.coefficients = np.linalg.inv(self.basis(self.points))
        self.mean = np.array([
            _cell_integral(cell, lambda x: self.basis(x)[:, i]) / cell.measure
            for i in range(len(self.points))
        ])

    def basis(self, points):
        return np.column_stack((np.ones(len(points)), (points - self.cell.center) / self.cell.scale))

    def interpolate(self, values):
        coefficients = self.coefficients @ values
        return AffineFluidField(self.cell.center, coefficients[0], coefficients[1:] / self.cell.scale)

    def pressure(self, values):
        coeffs = self.coefficients @ values
        d = self.cell.dimension
        exponents = [(0,) * d] + [tuple(row) for row in np.eye(d, dtype=int)]
        values = np.r_[coeffs[0], coeffs[1:] / self.cell.scale]
        return PressureCell(self.cell, dict(zip(exponents, values)))

    def project(self, field, degree=6):
        values = _finite_vector(field(self.points), len(self.points))
        target_mean = _cell_integral(self.cell, field, degree=degree) / self.cell.measure
        return values + (target_mean - self.integral(values) / self.cell.measure)

    def integral(self, values):
        return float(self.cell.measure * (self.mean @ (self.coefficients @ values)))


@dataclass(frozen=True)
class HydroState:
    pressure: tuple
    volume_strain: tuple


@dataclass(frozen=True)
class HydroIncrement:
    state: HydroState
    mechanics: object
    fluid: object
    mass_balance: tuple
    global_mass_balance: float
    global_relative_mass_error: float
    interface_flux_defect: tuple
    iterations: tuple


class FixedStressBEM:
    """Couple elastic BEM and transient seepage on matching regional meshes.

    Pressure and volumetric strain are interpolated on convex affine supports.
    The current increment is accepted only after an unshifted fluid solve,
    mechanical equilibrium, and independent region and global mass checks.
    """

    def __init__(self, mechanics, regions, interfaces, supports, storage, alpha, *,
                 stabilization=None, gamma_w=9.81, vertical=None, conserve_mass=False, hydraulic_backend="dense"):
        self.mechanics = mechanics
        self.regions = tuple(regions)
        self.interfaces = tuple(interfaces)
        self.gamma_w = gamma_w
        self.vertical = vertical
        if hydraulic_backend not in ("dense","auto","fmm"):
            raise ValueError("Unknown hydraulic backend")
        self.hydraulic_backend = hydraulic_backend
        self.conserve_mass = conserve_mass
        self.kernel_cache = HydraulicQuadratureCache()
        count = len(self.regions)
        if count == 0 or len(mechanics.actions.regions) != count or len(supports) != count:
            raise ValueError("Same nonempty mechanical and hydraulic regions required")
        self.storage = _finite_vector(storage, count).copy()
        self.alpha = _finite_vector(alpha, count).copy()
        if np.any(self.storage < 0) or np.any((self.alpha < 0) | (self.alpha > 1)):
            raise ValueError("Nonnegative storage and Biot coefficient in [0,1] required")
        bulk = []
        self.cells = []
        for mechanical, hydraulic, cells in zip(mechanics.actions.regions, self.regions, supports):
            mesh, fluid = mechanical["mesh"], hydraulic.mesh
            if not np.array_equal(mesh.vertices, fluid.vertices) or not np.array_equal(mesh.elements, fluid.elements):
                raise ValueError("Mechanical and hydraulic geometry must match")
            cells = tuple(cells)
            if not cells:
                raise ValueError("Every region requires a support partition")
            validate_supports(cells)
            self.cells.append(tuple(_AffineCell(cell) for cell in cells))
            mat = mechanical["mat"]
            bulk.append(mat.E / (3 * (1 - 2 * mat.nu)))
        neighbors = [set() for _ in self.regions]
        for interface in self.interfaces:
            a, _ = interface.first
            b, _ = interface.second
            if not 0 <= a < count or not 0 <= b < count or a == b:
                raise ValueError("Hydraulic interface requires valid distinct regions")
            neighbors[a].add(b)
            neighbors[b].add(a)
        pending = set(range(count))
        while pending:
            root = pending.pop()
            component = [root]
            for current in component:
                for connected in sorted(neighbors[current] & pending):
                    pending.remove(connected)
                    component.append(connected)
            if not any(self.storage[r] > 0 or any(bc[0] in ("head", "pressure")
                       for bc in self.regions[r].boundary.values()) for r in component):
                raise ValueError("Closed zero-storage Biot component requires a coupled null-space treatment")
        self.L = (self.alpha**2 / np.array(bulk) if stabilization is None
                  else _finite_vector(stabilization, count).copy())
        if np.any(self.L < 0):
            raise ValueError("Nonnegative fixed-stress stabilization required")
        for array in (self.storage, self.alpha, self.L):
            array.setflags(write=False)
        self._reduced_operator = None
        self.n = (self.regions[0].mesh.dimension + 1) * sum(map(len, self.cells))

    def _partition(self, values):
        n = self.regions[0].mesh.dimension + 1
        start = 0
        for cells in self.cells:
            end = start + n * len(cells)
            yield values[start:end].reshape(-1, n)
            start = end

    def state_from_fields(self, pressure, volume_strain):
        """Sample prescribed initial fields; provide one callable per region."""
        if len(pressure) != len(self.cells) or len(volume_strain) != len(self.cells):
            raise ValueError("Initial pressure and strain required for each region")
        p, e = [], []
        for cells, pf, ef in zip(self.cells, pressure, volume_strain):
            for cell in cells:
                p.extend(cell.project(pf))
                e.extend(_finite_vector(ef(cell.points), len(cell.points)))
        return HydroState(tuple(p), tuple(e))

    def _mechanical(self, pressure, plastic=None):
        cells = [[cell.pressure(values) for cell, values in zip(partition, chunk)]
                 for partition, chunk in zip(self.cells, self._partition(pressure))]
        solution = (self.mechanics.solve(cells, self.alpha) if plastic is None
                    else self.mechanics.solve(cells, self.alpha, plastic=plastic))
        strains = []
        for r, partition in enumerate(self.cells):
            material = self.mechanics.actions.regions[r]["mat"]
            points = np.concatenate([cell.points for cell in partition])
            _, _, effective, _ = solution.evaluate(r, points)
            trace = np.trace(effective, axis1=1, axis2=2).copy()
            if plastic is not None:
                for cell, stress in plastic[r]:
                    halfspaces = ((points-cell.vertices[0]) @ cell.equations[:, :-1].T
                                  + cell.equations[:, -1])
                    distance = halfspaces.max(axis=1)
                    if np.any(abs(distance) <= 1e-10*cell.scale):
                        raise ValueError("Hydraulic support points must avoid plastic support faces")
                    inside = distance < 0
                    trace[inside] += np.trace(stress.evaluate(points[inside]), axis1=1, axis2=2)
            strains.extend(trace * (1 - 2 * material.nu) / material.E)
        return np.array(strains), solution

    def _fluid(self, old_pressure, strain_delta, iterate_pressure, sources, dt, stabilization):
        history = []
        for cells, old, strain, iterate, source, s, l in zip(
                self.cells, self._partition(old_pressure), self._partition(strain_delta),
                self._partition(iterate_pressure), sources, self.storage, stabilization):
            storage = s + l
            data = []
            for cell, p, e, prior in zip(cells, old, strain, iterate):
                weighted = (s * p + l * prior) / storage if storage else p
                data.append(FluidHistoryCell(cell.cell, cell.interpolate(weighted),
                                             cell.interpolate(e), source))
            history.append(data)
        solution = backward_euler_seepage(
            self.regions, self.interfaces, history, self.storage + stabilization, self.alpha,
            dt, gamma_w=self.gamma_w, vertical=self.vertical, conserve_mass=self.conserve_mass, kernel_cache=self.kernel_cache, backend=self.hydraulic_backend)
        # Store the same discrete pressure integral used in the conservative
        # BEM constraint. A second rule would change fluid content on commit.
        degree = MASS_QUADRATURE_ORDER if self.conserve_mass else 6
        projected = []
        for i, partition in enumerate(self.cells):
            op = solution._operators[i]
            def pressure_field(points):
                head = solution._head_at(i, points - op.origin, backend=self.hydraulic_backend)
                return self.gamma_w * (head - points @ solution._vertical)

            projected.extend(cell.project(pressure_field, degree) for cell in partition)
        pressure = np.concatenate(projected)
        return pressure, solution

    def _reduction_key(self, dt, sources):
        # Mechanical maps are fixed at construction. Hydraulic BC values enter
        # only the intercept; changes of type or conservative projection do not.
        boundary_types = tuple(tuple(sorted((index, bc[0]) for index, bc in region.boundary.items()))
                               for region in self.regions)
        return (dt, boundary_types, self.hydraulic_backend, self.conserve_mass, tuple(map(callable, sources)))

    def _linear_blocks(self, modes, fluid_columns):
        if not np.any(self.alpha):
            return np.zeros_like(modes), np.zeros_like(modes)
        zeros = np.zeros(self.n)
        e0, _ = self._mechanical(zeros)
        E = np.column_stack([self._mechanical(mode)[0] - e0 for mode in modes])
        return E, fluid_columns()

    def advance(self, state, sources, dt, *, monolithic=False, reduced=False,
                max_iterations=100, plastic=None):
        """Advance one trial with prescribed regional (support, C:epsilon_p) pairs.

        Pass the previously accepted total strain in state and the current
        trial's total plastic eigenstress. This call does not commit history.
        """
        if monolithic and reduced:
            raise ValueError("Choose one coupled solution method")
        direct = monolithic or reduced
        if plastic is not None:
            plastic = tuple(tuple(cells) for cells in plastic)

        def mechanical_response(p):
            return self._mechanical(p, plastic)
        old_p = _finite_vector(state.pressure, self.n)
        old_e = _finite_vector(state.volume_strain, self.n)
        if not np.isfinite(dt) or dt <= 0 or len(sources) != len(self.cells) or max_iterations < 1:
            raise ValueError("Positive time step, iteration budget and regional fluid sources required")
        zeros = np.zeros(self.n)
        unstabilized = np.zeros_like(self.L)

        def fluid_response(strain_delta):
            return self._fluid(old_p, strain_delta, zeros, sources, dt, unstabilized)

        if direct:
            # Assemble two independent linear response blocks and solve simultaneously.
            e0, _ = mechanical_response(zeros)
            p0, _ = fluid_response(-old_e)
            modes = np.eye(self.n)
            def fluid_columns():
                # A unit total strain is outside the small-strain scale and
                # can make conservative collocation reject an artificial load.
                amplitude = 1e-3 if reduced or plastic is not None else 1.
                return np.column_stack([
                    (fluid_response(amplitude*mode - old_e)[0] - p0)/amplitude
                    for mode in modes
                ])

            if reduced:
                key = self._reduction_key(dt, sources)
                cached = self._reduced_operator
                if cached is None or cached[0] != key:
                    E, F = self._linear_blocks(modes, fluid_columns)
                    cached = (key, F, factor(modes - F @ E))
                    self._reduced_operator = cached
                _, F, pressure_factor = cached
                p = lu_solve(pressure_factor, p0 + F @ e0)
            else:
                E = np.column_stack([mechanical_response(mode)[0] - e0 for mode in modes])
                F = fluid_columns()
                p = _solve(np.block([[modes, -E], [-F, modes]]), np.r_[e0, p0])[self.n:]
        else:
            p = old_p
        strain, mechanical = mechanical_response(p)
        records = []
        audited_pressure, fluid = fluid_response(strain - old_e)
        def mass_balance(p, strain, fluid):
            ledger = []
            for cells, dP, dE, storage, alpha, source, flux in zip(
                    self.cells, self._partition(p - old_p), self._partition(strain - old_e),
                    self.storage, self.alpha, sources, fluid.net_boundary_flux):
                storage_integral = sum(storage * cell.integral(delta) for cell, delta in zip(cells, dP))
                strain_integral = sum(alpha * cell.integral(delta) for cell, delta in zip(cells, dE))
                production = dt * sum(_cell_integral(cell.cell, source) for cell in cells)
                terms = [storage_integral, strain_integral, dt * flux, -production]
                residual = sum(terms)
                scale = max(1e-9, sum(map(abs, terms)))
                ledger.append(dict(storage=storage_integral, strain=strain_integral, outflow=dt * flux,
                                   source=production, residual=residual, relative_error=abs(residual) / scale,
                                   scale=scale))
            residual = sum(item["residual"] for item in ledger)
            relative = abs(residual) / sum(item["scale"] for item in ledger)
            interface_defect = tuple(dt * q for q in fluid.interface_flux_defect)
            return ledger, residual, relative, interface_defect

        for _ in range(1 if direct else max_iterations):
            if not direct:
                if np.any(self.L):
                    trial, _ = self._fluid(old_p, strain - old_e, p, sources, dt, self.L)
                    shifted_audit, _ = self._fluid(
                        old_p, strain - old_e, audited_pressure, sources, dt, self.L)
                    # Apply only the stabilization response to the defect. This
                    # keeps the unshifted collocation equations as the fixed point
                    # even when shifted and unshifted quadratures differ.
                    p = audited_pressure + (trial - shifted_audit)
                else:
                    p = audited_pressure
                strain, mechanical = mechanical_response(p)
                audited_pressure, fluid = fluid_response(strain - old_e)
            error = np.linalg.norm(p - audited_pressure) / max(1e-8, np.linalg.norm(p), np.linalg.norm(audited_pressure))
            records.append(float(error))
            if max(error, mechanical.boundary_residual, fluid.residual) <= 1e-8:
                ledger, residual, relative, interface_defect = mass_balance(p, strain, fluid)
                mass_failed = (max(relative, *(item["relative_error"] for item in ledger)) > 1e-7
                               or any(abs(q) > 1e-7 * sum(item["scale"] for item in ledger)
                                      for q in interface_defect))
                if not mass_failed:
                    break
                if direct or error <= 10 * np.finfo(float).eps:
                    raise RuntimeError(f"Biot increment rejected by independent mass ledger: {ledger}")
        else:
            if max(error, mechanical.boundary_residual, fluid.residual) <= 1e-8:
                raise RuntimeError(f"Biot increment rejected by independent mass ledger: {ledger}")
            raise RuntimeError(f"Biot increment rejected at physical residual {records[-1]:.6g}")

        return HydroIncrement(HydroState(tuple(p), tuple(strain)), mechanical, fluid,
                              tuple(ledger), residual, relative, interface_defect, tuple(records))
