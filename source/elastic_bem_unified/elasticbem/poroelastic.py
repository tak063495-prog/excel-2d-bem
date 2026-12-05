"""Linear, saturated poroelastic building blocks for the Python BEM."""
from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from .axial_diffusion import AxialHeadHistory, AxialParticular, LayeredAffineParticular, SlabBoundaryCorrection
from .gravity import boundary_rhs, measure
from .model import BoundaryActions
from .plastic_integrals import source_displacement, source_fields
from .plastic_support import PolynomialStress, validate_supports
from .precision import fields
from .seepage import AffineFluidField, _finite_vector, _solve, _unit_vertical, solve_seepage


@dataclass(frozen=True)
class PressureCell:
    """Degree 0–2 pressure polynomial, in kPa, centered at cell.center."""

    cell: object
    coefficients: dict

    def isotropic(self, factor=1.0):
        if any(np.ndim(value) != 0 or np.iscomplexobj(value)
               for value in self.coefficients.values()):
            raise ValueError("Pressure coefficients must be real scalars")
        return PolynomialStress(self.cell.center, {
            exponents: np.eye(3) * (factor * value)
            for exponents, value in self.coefficients.items()
        })


@dataclass
class OneWayResult:
    displacement: tuple
    traction: tuple
    boundary_residual: float
    relative_force_imbalance: float
    net_force: np.ndarray
    _actions: BoundaryActions
    _pressure: tuple
    _alpha: tuple
    _plastic: tuple

    def evaluate(self, region, points):
        """Return displacement, total stress, effective stress and pore pressure."""
        item = self._actions.regions[region]
        mesh, mat = item["mesh"], item["mat"]
        points = np.asarray(points, float)
        displacement, total, reports = fields(
            points, mesh, mat, self.displacement[region], self.traction[region])
        if not all(report["converged"] for report in reports):
            raise RuntimeError("Mechanical interior quadrature did not converge")
        pressure = np.zeros(len(points))
        for cell, polynomial in self._pressure[region]:
            evaluation = cell.equations
            delta = points - cell.vertices[0]
            halfspaces = delta @ evaluation[:, :-1].T + evaluation[:, -1]
            on_cell = (halfspaces.max(axis=1) <= 1e-10 * cell.scale)
            on_face = np.abs(halfspaces.max(axis=1)) <= 1e-10 * cell.scale
            if np.any(on_face):
                raise ValueError("Request an interior offset from pressure support faces")
            pressure[on_cell] += polynomial.evaluate(points[on_cell])[:, 0, 0]
            if self._alpha[region] != 0 and any(np.any(v) for v in polynomial.coefficients.values()):
                stress = PolynomialStress(polynomial.center, {
                    exponents: self._alpha[region] * value
                    for exponents, value in polynomial.coefficients.items()
                })
                addition = source_fields(points, cell, stress, mat, extended_gauss_3d=True)
                displacement += addition.displacement
                total += addition.stress
        for cell, stress in self._plastic[region]:
            addition = source_fields(points, cell, stress, mat, extended_gauss_3d=True)
            displacement += addition.displacement
            total += addition.stress
        effective = total + self._alpha[region] * pressure[:, None, None] * np.eye(3)
        return displacement, total, effective, pressure


class OneWayElasticity:
    """Reuse bonded mechanical BEM with prescribed pressure eigenstress.

    Mechanical traction BCs are total traction. Existing mechanical gravity
    represents the total saturated-mixture body force. Supported states are
    plane strain and 3D.
    """

    def __init__(self, model):
        if model.get("state") == "plane_stress":
            raise ValueError("Poroelastic plane stress is unsupported")
        self.actions = actions = BoundaryActions.from_model(model)
        eye = np.eye(actions.n)
        matrix = np.column_stack([actions.matvec(eye[:, i]) for i in range(actions.n)])
        self._factor = lu_factor(matrix)
        self._matrix = matrix
        gravity = [boundary_rhs(r["mesh"], r["mat"])[0].ravel() for r in actions.regions]
        self._rhs = np.concatenate(gravity) - actions.apply(actions.u0, actions.t0)

    def solve(self, pressure, alpha, *, plastic=None):
        actions = self.actions
        count = len(actions.regions)
        alpha = _finite_vector(alpha, count)
        if np.any((alpha < 0) | (alpha > 1)) or len(pressure) != count:
            raise ValueError("Specify pressure cells and Biot coefficient in [0,1] per region")
        plastic = tuple(tuple(cells) for cells in plastic) if plastic is not None else ((),)*count
        if len(plastic) != count:
            raise ValueError("Specify plastic eigenstress cells per region")
        rhs = self._rhs.copy()
        represented = []
        for i, (region, cells) in enumerate(zip(actions.regions, pressure)):
            cells = tuple(cells)
            validate_supports([item.cell for item in cells])
            mesh = region["mesh"]
            local = mesh.recentered()
            polynomials = []
            for item in cells:
                cell = item.cell
                if cell.dimension != mesh.dimension or not local.inside(cell.center - mesh.vertices[0]):
                    raise ValueError("Pressure cells must belong to their mechanical host")
                for vertex in cell.vertices - mesh.vertices[0]:
                    if (min(local.closest(e, vertex)[1] for e in range(local.ne)) > 1e-10 * mesh.scale
                        and not local.inside(vertex)):
                        raise ValueError("Pressure cell vertex outside its mechanical host")
                polynomial = item.isotropic()
                polynomials.append((cell, polynomial))
                if alpha[i] and any(np.any(v) for v in polynomial.coefficients.values()):
                    action, reports = source_displacement(mesh.x, cell, item.isotropic(alpha[i]), region["mat"], extended_gauss_3d=True)
                    if not all(report["converged"] for report in reports):
                        raise RuntimeError("Pressure boundary action did not converge")
                    rhs[actions.offsets[i]:actions.offsets[i + 1]] += action.ravel()
            validate_supports([cell for cell, _ in plastic[i]])
            for cell, stress in plastic[i]:
                if (cell.dimension != mesh.dimension or not local.inside(cell.center - mesh.vertices[0])
                        or any(min(local.closest(e, vertex)[1] for e in range(local.ne)) > 1e-10 * mesh.scale
                               and not local.inside(vertex) for vertex in cell.vertices - mesh.vertices[0])):
                    raise ValueError("Plastic cells must belong to their mechanical host")
                action, reports = source_displacement(mesh.x, cell, stress, region["mat"],
                                                      extended_gauss_3d=True)
                if not all(report["converged"] for report in reports):
                    raise RuntimeError("Plastic boundary action did not converge")
                rhs[actions.offsets[i]:actions.offsets[i + 1]] += action.ravel()
            represented.append(tuple(polynomials))
        x = lu_solve(self._factor, rhs)
        residual = np.linalg.norm(self._matrix @ x - rhs) / max(np.linalg.norm(rhs), 1e-12)
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError("Mechanical boundary residual exceeds 1e-8")
        u, t = actions.decode(x)
        displacement = tuple(a + b for a, b in zip(u, actions.u0))
        traction = tuple(a + b for a, b in zip(t, actions.t0))
        net_force = np.zeros(actions.d)
        force_scale = 0.
        for region, tractions in zip(actions.regions, traction):
            mesh = region["mesh"]
            body_force = region["mat"].body_force * measure(mesh)
            force_scale += np.linalg.norm(body_force)
            net_force += body_force
            param, weights = mesh.regular_rule(32 if actions.d == 2 else 16)
            basis = mesh.shape(param)
            for e in range(mesh.ne):
                area = mesh.geometry(e, param)[1] * weights
                face = basis @ tractions[e * mesh.nfield:(e + 1) * mesh.nfield]
                net_force += area @ face
                force_scale += area @ np.linalg.norm(face, axis=1)
        relative_force = float(np.linalg.norm(net_force) / max(1e-10, force_scale))
        return OneWayResult(displacement, traction, float(residual), relative_force,
                            net_force, actions, tuple(represented), tuple(alpha), plastic)


@dataclass(frozen=True)
class FluidHistoryCell:
    """Pressure, volumetric strain increment and source sampled by callables."""

    cell: object
    old_pressure: object
    strain_increment: object
    fluid_source: object


def backward_euler_seepage(regions, interfaces, history, storage, alpha, dt, *,
                           gamma_w=9.81, vertical=None, gauge_head=0.0, conserve_mass=False, kernel_cache=None, backend="dense"):
    """One BE fluid step for prescribed strain increment, using head as unknown."""
    regions = tuple(regions)
    count = len(regions)
    storage = _finite_vector(storage, count)
    alpha = _finite_vector(alpha, count)
    if (np.any(storage < 0) or np.any((alpha < 0) | (alpha > 1)) or len(history) != count
            or count == 0 or not np.isfinite(dt) or dt <= 0
            or not np.isfinite(gamma_w) or gamma_w <= 0):
        raise ValueError("Finite material, history and positive time step required")
    if any(r.storage_rate != 0 for r in regions):
        raise ValueError("History determines the BE storage rate")
    axis = _unit_vertical(regions[0].mesh.dimension, vertical)
    shifted, sources, references, gradients, particular = [], [], [], [], []
    for region, cells, s, a in zip(regions, history, storage, alpha):
        cells = tuple(cells)
        if s > 0 and not cells:
            raise ValueError("Positive storage requires a history support partition")
        validate_supports([item.cell for item in cells])
        mesh = region.mesh.recentered()
        origin = region.mesh.vertices[0]
        volume = 0.0
        for e in range(mesh.ne):
            param, w = mesh.regular_rule()
            y, j, n = mesh.geometry(e, param)
            volume += (w * j) @ np.einsum("ij,ij->i", y, n) / mesh.dimension
        for item in cells:
            cell = item.cell
            if cell.dimension != mesh.dimension or not mesh.inside(cell.center - origin):
                raise ValueError("History support must belong to its hydraulic region")
            for vertex in cell.vertices - origin:
                if (min(mesh.closest(e, vertex)[1] for e in range(mesh.ne)) > 1e-10 * mesh.scale
                        and not mesh.inside(vertex)):
                    raise ValueError("History support vertex outside hydraulic region")
        if s > 0 and not np.isclose(sum(c.cell.measure for c in cells), volume, rtol=1e-10, atol=0):
            raise ValueError("Positive-storage history cells must cover the region")
        rate = s / dt
        shifted.append(replace(region, storage_rate=gamma_w * rate))

        def rhs(points, item, rate, a):
            old = _finite_vector(item.old_pressure(points), len(points))
            strain = _finite_vector(item.strain_increment(points) if callable(item.strain_increment)
                                    else np.full(len(points), item.strain_increment), len(points))
            source = _finite_vector(item.fluid_source(points) if callable(item.fluid_source)
                                    else np.full(len(points), item.fluid_source), len(points))
            return rate * (old + gamma_w * (points @ axis)) - (a / dt) * strain + source

        # Use the exact BIE for a constant reference head. Only the source
        # remainder is quadrature-integrated, preserving hydrostatic states.
        reference = float(rhs(cells[0].cell.center[None], cells[0], rate, a)[0]
                          / shifted[-1].storage_rate) if rate else 0.
        references.append(reference)
        constant_source = shifted[-1].storage_rate * reference
        terms = []
        for item in cells:
            if (isinstance(item.old_pressure, AffineFluidField)
                    and isinstance(item.strain_increment, AffineFluidField)
                    and isinstance(item.fluid_source, (float, int, np.floating))):
                center = item.cell.center
                gradient = (rate * (item.old_pressure.gradient + gamma_w * axis)
                            - a / dt * item.strain_increment.gradient)
                value = rhs(center[None], item, rate, a)[0] - constant_source
                field = AffineFluidField(center, value, gradient)
            else:
                def field(points, item=item, rate=rate, a=a, c=constant_source):
                    return rhs(points, item, rate, a) - c
            terms.append((item.cell, field))
        grad_head = np.zeros(mesh.dimension)
        if rate > 0 and len(terms) == 1 and isinstance(terms[0][1], AffineFluidField):
            # A full-region affine particular head has zero Laplacian. Its
            # prescribed normal flux must accompany its boundary head.
            cell, remainder = terms[0]
            grad_head = remainder.gradient / shifted[-1].storage_rate
            references[-1] += remainder.value / shifted[-1].storage_rate + grad_head @ (origin - cell.center)
            terms = [(cell, AffineFluidField(cell.center, 0., np.zeros(mesh.dimension)))]
        axial = None
        if (rate > 0 and len(cells) == 1 and isinstance(cells[0].old_pressure, AxialHeadHistory)
                and np.isscalar(cells[0].strain_increment) and np.isscalar(cells[0].fluid_source)):
            old = cells[0].old_pressure
            limits = (region.mesh.vertices - old.origin) @ old.axis
            if (old.gamma_w != gamma_w or not np.array_equal(old.vertical, axis)
                    or min(limits) < old.spline.x[0] - 1e-12 * mesh.scale
                    or max(limits) > old.spline.x[-1] + 1e-12 * mesh.scale):
                raise ValueError("History spline must cover the region and use the model head datum")
            axial = AxialParticular(old, region.conductivity, shifted[-1].storage_rate)
            references[-1] = (cells[0].fluid_source - a / dt * cells[0].strain_increment) / shifted[-1].storage_rate
            terms = [(cells[0].cell, AffineFluidField(cells[0].cell.center, 0., np.zeros(mesh.dimension)))]
        if rate > 0 and len(terms) > 1 and all(isinstance(f, AffineFluidField) for _, f in terms):
            axial = LayeredAffineParticular.from_partition(
                terms, region.conductivity, shifted[-1].storage_rate, 1e-13 * mesh.scale)
            if axial is not None:
                axial = SlabBoundaryCorrection(axial, region, references[-1], gamma_w, axis)
                terms = [(c, AffineFluidField(c.center, 0., np.zeros(mesh.dimension))) for c, _ in terms]
        particular.append(axial)
        gradients.append(grad_head)
        sources.append(tuple(terms))
    return solve_seepage(shifted, interfaces, gamma_w=gamma_w, vertical=axis,
                         gauge_head=gauge_head, sources=sources, _reference_head=references,
                         _conserve_mass=conserve_mass, _reference_gradient=gradients, _particular=particular, kernel_cache=kernel_cache, backend=backend)


@dataclass(frozen=True)
class CoupledStep:
    displacement: np.ndarray
    pressure: np.ndarray
    iterations: int
    mechanical_residual: float
    fluid_residual: float
    iteration_history: tuple


class LinearBiotStep:
    """Advance fixed linear discrete operators with immutable input history.

    The equations are A u - Q p = f and
    B (u-u_old) + M (p-p_old) + dt K p = dt q.
    L acts on the pressure increment within a fixed-stress iteration only.
    """

    def __init__(self, elasticity, pressure_load, strain_mass, storage, flow, stabilization):
        arrays = [np.asarray(a, float).copy() for a in
                  (elasticity, pressure_load, strain_mass, storage, flow, stabilization)]
        self.A, self.Q, self.B, self.M, self.K, self.L = arrays
        if self.A.ndim != 2 or self.M.ndim != 2:
            raise ValueError("Elasticity and storage must be matrices")
        n, m = len(self.A), len(self.M)
        expected = ((n, n), (n, m), (m, n), (m, m), (m, m), (m, m))
        if min(n, m) < 1 or any(a.shape != shape or not np.isfinite(a).all()
                               for a, shape in zip(arrays, expected)):
            raise ValueError("Finite, compatible Biot block matrices required")
        if not np.allclose(self.L, self.L.T) or min(np.linalg.eigvalsh(self.L)) < 0:
            raise ValueError("Stabilization must be symmetric positive semidefinite")
        for array in arrays:
            array.setflags(write=False)

    def solve(self, old_u, old_p, load, source, dt, *, monolithic=False,
              tolerance=1e-8, max_iterations=300):
        n, m = len(self.A), len(self.M)
        old_u = _finite_vector(old_u, n)
        old_p = _finite_vector(old_p, m)
        load = _finite_vector(load, n)
        source = _finite_vector(source, m)
        if not np.isfinite(dt) or dt <= 0 or not 0 < tolerance <= 1e-8 or max_iterations < 1:
            raise ValueError("Positive time step, iteration budget and tolerance <= 1e-8 required")
        hydraulic = self.M + dt * self.K
        history = self.B @ old_u + self.M @ old_p + dt * source

        def residual(u, p):
            mech = self.A @ u
            coupling = self.Q @ p
            storage = self.M @ (p - old_p)
            strain = self.B @ (u - old_u)
            flow = dt * (self.K @ p)
            fluid_source = dt * source
            return (
                np.linalg.norm(mech - coupling - load) /
                max(1e-12, sum(np.linalg.norm(v) for v in (mech, coupling, load))),
                np.linalg.norm(strain + storage + flow - fluid_source) /
                max(1e-12, sum(np.linalg.norm(v) for v in (strain, storage, flow, fluid_source)))
            )

        records = []
        if monolithic:
            root = _solve(np.block([[self.A, -self.Q], [self.B, hydraulic]]),
                          np.r_[load, history])
            u, p = root[:n], root[n:]
            records.append(residual(u, p))
        else:
            # Factor once per increment. The unstabilized equations certify acceptance.
            _solve(self.A, load)
            shifted = hydraulic + self.L
            _solve(shifted, history)
            mech_factor, fluid_factor = lu_factor(self.A), lu_factor(shifted)
            u, p = old_u, old_p
            for _ in range(max_iterations):
                p = lu_solve(fluid_factor, history - self.B @ u + self.L @ p)
                u = lu_solve(mech_factor, load + self.Q @ p)
                records.append(residual(u, p))
                if max(records[-1]) <= tolerance:
                    break
        if not np.isfinite(records[-1]).all() or max(records[-1]) > tolerance:
            raise RuntimeError(f"Biot increment rejected after {len(records)} iterations: {records[-1]}")
        return CoupledStep(u.copy(), p.copy(), len(records), *records[-1], tuple(records))


class LoadControlledPlate:
    """Single frictionless rigid plate with unknown normal displacement.

    The supplied model prescribes zero plate displacement in the selected axis
    and zero tangential traction. A scalar resultant replaces the prescribed
    displacement. Superposition is valid for the supported linear elastic model.
    """

    def __init__(self, model, region, panels, axis, resultant):
        from copy import deepcopy
        self.base = OneWayElasticity(model)
        self.actions = self.base.actions
        self.region = region
        self.axis = axis
        panels = tuple(panels)
        if (not 0 <= region < len(self.actions.regions) or not 0 <= axis < self.actions.d
                or not panels or len(set(panels)) != len(panels) or not np.isfinite(resultant)):
            raise ValueError("Invalid plate region, panels, axis or resultant")
        self.resultant = resultant
        host = self.actions.regions[region]
        mesh = host["mesh"]
        self.weights = np.zeros(len(mesh.x))
        s, w = mesh.regular_rule()
        if any(not isinstance(e, (int, np.integer)) or not 0 <= e < mesh.ne for e in panels):
            raise ValueError("Invalid plate panel")
        normal = mesh.normal[panels[0] * mesh.nfield]
        if abs(abs(normal[axis]) - 1) > 1e-10:
            raise ValueError("Plate must be normal to the specified axis")
        elevation = mesh.x[panels[0] * mesh.nfield, axis]
        expected_mask = np.arange(self.actions.d) == axis
        for panel in panels:
            cols = slice(panel * mesh.nfield, (panel + 1) * mesh.nfield)
            if (np.max(abs(mesh.curves[panel][:, axis] - elevation)) > 1e-10 * mesh.scale
                    or np.max(np.abs(mesh.normal[cols] - normal)) > 1e-10
                    or not np.all(host["mask"][cols] == expected_mask)
                    or np.any(host["values"][cols])):
                raise ValueError("Plate requires coplanar zero normal displacement and zero shear BCs")
            self.weights[cols] = (w * mesh.geometry(panel, s)[1]) @ mesh.shape(s)
        unit_model = deepcopy(model)
        conditions = []
        for bc in unit_model["regions"][region]["boundary_conditions"]:
            for panel in bc["elements"]:
                item = dict(bc, elements=[panel])
                if panel in panels:
                    values = np.asarray(bc["values"], float).copy()
                    values[..., axis] = 1.
                    item["values"] = values.tolist()
                conditions.append(item)
        unit_model["regions"][region]["boundary_conditions"] = conditions
        zero = [[] for _ in self.actions.regions]
        alpha = np.zeros(len(zero))
        origin = self.base.solve(zero, alpha)
        unit = OneWayElasticity(unit_model).solve(zero, alpha)
        self.du = tuple(u - v for u, v in zip(unit.displacement, origin.displacement))
        self.dt = tuple(t - v for t, v in zip(unit.traction, origin.traction))
        zeros = tuple(np.zeros_like(v) for v in self.du)
        hu = self.actions.apply(self.du, zeros)
        minus_gt = self.actions.apply(zeros, self.dt)
        self.unit_residual = np.linalg.norm(hu + minus_gt) / max(
            1e-12, np.linalg.norm(hu) + np.linalg.norm(minus_gt))
        if self.unit_residual > 1e-8:
            raise RuntimeError("Unit-load plate field failed independent boundary audit")
        self.stiffness = self.weights @ self.dt[region][:, axis]
        if not np.isfinite(self.stiffness) or self.stiffness <= 0:
            raise ValueError("Plate reaction must constrain rigid motion")

    def solve(self, pressure, alpha, *, plastic=None):
        initial = self.base.solve(pressure, alpha, plastic=plastic)
        reaction = self.weights @ initial.traction[self.region][:, self.axis]
        travel = (self.resultant - reaction) / self.stiffness
        u = tuple(x + travel * du for x, du in zip(initial.displacement, self.du))
        t = tuple(x + travel * dt for x, dt in zip(initial.traction, self.dt))
        residual = self.weights @ t[self.region][:, self.axis] - self.resultant
        if abs(residual) > 1e-8 * max(1e-10, abs(self.resultant), abs(reaction)):
            raise RuntimeError("Plate resultant residual exceeds tolerance")
        net = np.zeros(self.actions.d)
        scale = 0.
        for r, traction in zip(self.actions.regions, t):
            mesh = r["mesh"]
            body = r["mat"].body_force * measure(mesh)
            net += body
            scale += np.linalg.norm(body)
            s, w = mesh.regular_rule(32 if self.actions.d == 2 else 16)
            for panel in range(mesh.ne):
                values = mesh.shape(s) @ traction[panel * mesh.nfield:(panel + 1) * mesh.nfield]
                area = w * mesh.geometry(panel, s)[1]
                net += area @ values
                scale += area @ np.linalg.norm(values, axis=1)
        return replace(initial, displacement=u, traction=t, net_force=net,
                       boundary_residual=max(initial.boundary_residual, self.unit_residual),
                       relative_force_imbalance=float(np.linalg.norm(net) / max(1e-10, scale)))
