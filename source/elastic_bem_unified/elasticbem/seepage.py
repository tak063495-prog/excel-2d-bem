"""Dense scalar boundary elements for saturated, isotropic seepage.

The unknown is total head in metres. Flux is positive out of each region.
The optional shifted operator solves (-div(k grad) + storage_rate) head = source.
"""
from dataclasses import dataclass
from collections import OrderedDict
from hashlib import sha256

import numpy as np
from scipy.linalg import LinAlgWarning, solve
from scipy.linalg.lapack import dgglse
from scipy.special import k0, k1
from math import factorial
import warnings


MASS_QUADRATURE_ORDER = 8

from .meshes import Mesh
from .rules import gauss01


def _solve(matrix, rhs):
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        try:
            return solve(matrix, rhs)
        except (np.linalg.LinAlgError, LinAlgWarning) as error:
            raise ValueError("Singular or ill-conditioned hydraulic system") from error


def _volume_rule(cell, degree):
    local = cell.mesh.recentered()
    center = cell.center - cell.vertices[0]
    t, w = gauss01(degree)
    for e in range(local.ne):
        params, weights = local.regular_rule(degree)
        y, jac, normal = local.geometry(e, params)
        ray = y - center
        angular = weights * jac * np.einsum("ij,ij->i", ray, normal)
        points = cell.center + ray[:, None, :] * t[None, :, None]
        volume_weights = angular[:, None] * (w * t**(local.dimension - 1))
        yield points.reshape(-1, local.dimension), volume_weights.ravel()


def _cell_integral(cell, function, degree=12):
    """Independent regular volume quadrature in cones around the cell center."""
    if isinstance(function, (float, int, np.floating)):
        if not np.isfinite(function):
            raise ValueError("Finite constant fluid source required")
        return float(function * cell.measure)
    return sum(float(weights @ _finite_vector(function(points), len(points)))
               for points, weights in _volume_rule(cell, degree))


def _finite_vector(values, count):
    if np.iscomplexobj(values):
        raise ValueError("Real hydraulic data required")
    data = np.asarray(values, dtype=float)
    if data.shape != (count,) or not np.all(np.isfinite(data)):
        raise ValueError("Finite hydraulic values must match the point count")
    return data


def _unit_vertical(dimension, vertical):
    if vertical is None:
        return np.eye(dimension)[-1]
    axis = _finite_vector(vertical, dimension)
    if not np.isclose(np.linalg.norm(axis), 1, rtol=0, atol=1e-12):
        raise ValueError("Vertical direction must be a unit vector")
    return axis


@dataclass(frozen=True)
class HydraulicRegion:
    """Boundary maps panel indices to (head|pressure|flux, scalar or callable).

    A callable receives world coordinates shaped (n, dimension). Interface
    panels are left out of the boundary map. Conductivity is in m/s.
    """

    mesh: Mesh
    conductivity: float
    boundary: dict
    storage_rate: float = 0.0


@dataclass(frozen=True)
class HydraulicInterface:
    """Two geometrically matching panels, identified by (region, panel)."""

    first: tuple
    second: tuple


def _laplace(dimension, distance, length):
    if dimension == 2:
        return np.log(length / distance) / (2 * np.pi), -1 / (2 * np.pi * distance)
    return 1 / (4 * np.pi * distance), -1 / (4 * np.pi * distance**2)


def _kernel(dimension, distance, length, shift):
    if shift == 0:
        return _laplace(dimension, distance, length)
    scaled = shift * distance
    if dimension == 2:
        return k0(scaled) / (2 * np.pi), -shift * k1(scaled) / (2 * np.pi)
    value = np.exp(-scaled) / (4 * np.pi * distance)
    return value, -(1 + scaled) * value / distance


_RADIAL_SERIES = tuple(tuple((-1)**j / (factorial(j) * (j + n + 1)) for j in range(11))
                       for n in range(3))


def _radial_moments(a):
    """Integrals of t**n exp(-a*t) on [0,1] for n=0,1,2."""
    small = a < .1
    out = [np.empty_like(a) for _ in range(3)]
    if np.any(small):
        for values, coefficients in zip(out, _RADIAL_SERIES):
            values[small] = np.polynomial.polynomial.polyval(a[small], coefficients)
    large = ~small
    if np.any(large):
        x = a[large]
        decay = np.exp(-x)
        out[0][large] = -np.expm1(-x) / x
        out[1][large] = (out[0][large] - decay) / x
        out[2][large] = (2 * out[1][large] - decay) / x
    return out


@dataclass(frozen=True)
class AffineFluidField:
    center: np.ndarray
    value: float
    gradient: np.ndarray

    def __post_init__(self):
        center = np.array(self.center, dtype=float, copy=True)
        if center.shape not in ((2,), (3,)) or not np.isfinite(center).all():
            raise ValueError("Finite 2D or 3D affine field center required")
        gradient = _finite_vector(self.gradient, len(center)).copy()
        if not np.isscalar(self.value) or not np.isrealobj(self.value) or not np.isfinite(self.value):
            raise ValueError("Finite real affine field value required")
        center.setflags(write=False)
        gradient.setflags(write=False)
        object.__setattr__(self, "center", center)
        object.__setattr__(self, "gradient", gradient)

    def __call__(self, points):
        return self.value + (points - self.center) @ self.gradient


class HydraulicQuadratureCache:
    """Size-limited cache for geometry-only influence matrices during a time history."""

    def __init__(self, max_bytes=128 * 1024**2):
        if not isinstance(max_bytes, int) or max_bytes <= 0:
            raise ValueError("Positive kernel-cache capacity in bytes required")
        self.max_bytes = max_bytes
        self.used = 0
        self.entries = OrderedDict()

    def rows(self, op, points, collocate, gradient):
        key = (op.geometry_key, op.shift, points.shape, points.tobytes(), collocate, gradient)
        if key in self.entries:
            size, matrices = self.entries.pop(key)
            self.entries[key] = size, matrices
            return matrices
        matrices = op._assemble_rows(points, collocate, gradient)
        size = sum(v.nbytes for v in matrices) + len(key[3])
        if size <= self.max_bytes:
            while self.entries and self.used + size > self.max_bytes:
                _, (removed, _) = self.entries.popitem(last=False)
                self.used -= removed
            for matrix in matrices:
                matrix.setflags(write=False)
            self.entries[key] = size, matrices
            self.used += size
        return matrices


class _RegionOperator:
    def __init__(self, region, kernel_cache=None):
        self.kernel_cache = kernel_cache
        self.region = region
        self.particular = None
        self.mesh = region.mesh.recentered()
        self.origin = region.mesh.vertices[0]
        if kernel_cache is not None:
            m = self.mesh
            self.geometry_key = (m.dimension, m.order, m.boundary_order, m.self_order, m.boundary_de_level,
                                 m.vertices.shape, m.elements.shape, sha256(m.vertices.tobytes()).digest(),
                                 sha256(m.elements.tobytes()).digest(), m.elements.dtype.str)
        self.k = region.conductivity
        rate = region.storage_rate
        if not np.isscalar(self.k) or not np.isfinite(self.k) or self.k <= 0:
            raise ValueError("Positive finite scalar conductivity required")
        if not np.isscalar(rate) or not np.isfinite(rate) or rate < 0:
            raise ValueError("Finite nonnegative storage rate required")
        # sqrt(rate) / sqrt(k) avoids an unnecessary overflow in rate / k.
        self.shift = np.sqrt(rate) / np.sqrt(self.k)
        if not np.isfinite(self.shift):
            raise ValueError("Hydraulic shift outside representable range")
        self.length = 2 * self.mesh.scale
        self.d = self.mesh.dimension
        self.area = np.zeros(len(self.mesh.x))
        self.volume = 0.0
        for e in range(self.mesh.ne):
            params, weights = self.mesh.regular_rule()
            points, jac, normals = self.mesh.geometry(e, params)
            self.area[self.panel(e)] = (weights * jac) @ self.mesh.shape(params)
            self.volume += (weights * jac) @ np.einsum("ij,ij->i", points, normals) / self.d

    def reference_traces(self, reference, gradient):
        head, grad = self.reference_at(self.mesh.x, reference, gradient)
        return head, -self.k * np.sum(grad * self.mesh.normal, axis=1)

    def reference_at(self, local, reference, gradient):
        head = reference + local @ gradient
        if self.particular is None:
            return head, np.broadcast_to(gradient, local.shape)
        add_head, add_gradient = self.particular(local + self.origin)
        return head + add_head, gradient + add_gradient

    def panel(self, e):
        return slice(e * self.mesh.nfield, (e + 1) * self.mesh.nfield)

    def boundary_rows(self, points, collocate=False, gradient=False):
        if self.kernel_cache is not None:
            return self.kernel_cache.rows(self, np.asarray(points, float), collocate, gradient)
        return self._assemble_rows(points, collocate, gradient)

    def regular_data(self):
        mesh=self.mesh
        regular = []
        param, weights = mesh.regular_rule()
        basis = mesh.shape(param)
        for e in range(mesh.ne):
            y, jac, normal = mesh.geometry(e, param)
            regular.append((y, normal, (weights * jac)[:, None] * basis))
        return tuple(map(np.asarray, zip(*regular)))

    def _assemble_rows(self, points, collocate, gradient, first_index=0, regular_data=None):
        mesh = self.mesh
        shape = (len(points), len(mesh.x), self.d) if gradient else (len(points), len(mesh.x))
        double = np.zeros(shape)
        single = np.zeros(shape)
        bounds = mesh.v[::mesh.nfield]
        positions,normals,weights=self.regular_data() if regular_data is None else regular_data
        for i, point in enumerate(points):
            index = first_index + i
            gap = np.maximum(np.maximum(bounds[:, 0] - point, point - bounds[:, 1]), 0.)
            far = np.linalg.norm(gap, axis=1) > .2 * mesh.element_length
            if collocate:
                far[index // mesh.nfield] = False
            distances = positions[far] - point
            distance = np.linalg.norm(distances, axis=2)
            unit = distances / distance[..., None]
            cosine = np.einsum("eqa,eqa->eq", unit, normals[far])
            val, deriv = _kernel(self.d, distance, self.length, self.shift)
            if gradient:
                radial = self.shift**2 * val - self.d * deriv / distance
                dk = -(radial * cosine)[..., None] * unit
                dk -= (deriv / distance)[..., None] * normals[far]
                double[i].reshape(mesh.ne, mesh.nfield, self.d)[far] = np.einsum(
                    "eqk,eqa->eka", weights[far], dk)
                single[i].reshape(mesh.ne, mesh.nfield, self.d)[far] = np.einsum(
                    "eqk,eqa->eka", weights[far], -deriv[..., None] * unit)
            else:
                double[i].reshape(mesh.ne, mesh.nfield)[far] = np.einsum(
                    "eq,eqk->ek", deriv * cosine, weights[far])
                single[i].reshape(mesh.ne, mesh.nfield)[far] = np.einsum(
                    "eq,eqk->ek", val, weights[far])
            laplace_row_sum = 0.
            if collocate:
                _, dl = _laplace(self.d, distance, self.length)
                laplace_row_sum = np.einsum("eq,eqk->", cosine * dl, weights[far])
            for e in np.flatnonzero(~far):
                own = collocate and index // mesh.nfield == e
                param = mesh.param_nodes[index % mesh.nfield] if own else None
                s, w = mesh.integration_rule(e, point, self_param=param,
                                             level=max(2, mesh.boundary_de_level))
                _, jac, normal = mesh.geometry(e, s)
                delta = mesh.separation(e, s, point, self_param=param)
                distance = np.linalg.norm(delta, axis=1)
                unit = delta / distance[:, None]
                cosine = np.einsum("ij,ij->i", unit, normal)
                if own and mesh.planar[e]:
                    cosine[:] = 0
                val, derivative = _kernel(self.d, distance, self.length, self.shift)
                weighted = (w * jac)[:, None] * mesh.shape(s)
                col = self.panel(e)
                if gradient:
                    radial = self.shift**2 * val - self.d * derivative / distance
                    dk = -(radial * cosine)[:, None] * unit
                    dk -= (derivative / distance)[:, None] * normal
                    double[i, col] = weighted.T @ dk
                    single[i, col] = weighted.T @ (-derivative[:, None] * unit)
                else:
                    double[i, col] = (cosine * derivative) @ weighted
                    single[i, col] = val @ weighted
                    if collocate:
                        _, dl = _laplace(self.d, distance, self.length)
                        laplace_row_sum += (cosine * dl) @ (w * jac)
            if collocate:
                double[i, index] -= laplace_row_sum
        return double, single

    def _affine_source_surface(self, points, support, source):
        """Green's identity with the affine particular solution F/storage_rate.

        Subtract the constant Laplace double layer to include the correct
        interior, exterior, and on-face free term with one expression.
        """
        mesh = support.mesh.recentered()
        offset = support.vertices[0] - self.origin
        rate = self.region.storage_rate
        grad = source.gradient / rate
        result = np.zeros(len(points))
        at_target = source(points + self.origin) / rate
        for e in range(mesh.ne):
            params, weights = mesh.regular_rule(24)
            y, jac, normal = mesh.geometry(e, params)
            lower, upper = mesh.v[e * mesh.nfield]
            local = points - offset
            gap = np.maximum(np.maximum(lower - local, local - upper), 0.)
            far = np.linalg.norm(gap, axis=1) > .25 * mesh.element_length[e]
            ids = np.flatnonzero(far)
            for start in range(0, len(ids), 32):
                idx = ids[start:start + 32]
                delta = y[None] - local[idx, None]
                radius = np.linalg.norm(delta, axis=2)
                cosine = np.einsum("bqd,qd->bq", delta, normal) / radius
                val, dk = _kernel(self.d, radius, self.length, self.shift)
                _, dl = _laplace(self.d, radius, self.length)
                integrand = cosine * (dk * (delta @ grad) + (dk - dl) * at_target[idx, None])
                integrand -= val * (normal @ grad)
                result[idx] += integrand @ (weights * jac)
            for idx in np.flatnonzero(~far):
                point = local[idx]
                param, distance = mesh.closest(e, point)
                on_face = distance <= 1e-13 * mesh.scale
                s, w = mesh.integration_rule(e, point, order=32, level=max(2, mesh.boundary_de_level),
                                             self_param=param if on_face else None)
                keep = w != 0
                s, w = s[keep], w[keep]
                _, j, normals = mesh.geometry(e, s)
                delta = mesh.separation(e, s, point, self_param=param if on_face else None)
                radius = np.linalg.norm(delta, axis=1)
                val, dk = _kernel(self.d, radius, self.length, self.shift)
                if on_face and mesh.planar[e]:
                    integrand = -val * (normals @ grad)
                else:
                    _, dl = _laplace(self.d, radius, self.length)
                    cosine = np.einsum("qd,qd->q", delta, normals) / radius
                    integrand = cosine * (dk * (delta @ grad) + (dk - dl) * at_target[idx])
                    integrand -= val * (normals @ grad)
                result[idx] += (w * j) @ integrand
        return result

    def source_action(self, points, sources, gradient=False):
        """Integrate a source over closed supports by the radial divergence identity."""
        result = np.zeros((len(points), self.d) if gradient else len(points))
        radius, rw = gauss01(96)
        for support, source in sources:
            if isinstance(source, AffineFluidField) and source.value == 0 and not np.any(source.gradient):
                continue
            if support.dimension != self.d:
                raise ValueError("Source support dimension mismatch")
            if (not gradient and isinstance(source, AffineFluidField) and self.d == 3
                    and .5 <= self.shift * support.scale <= 30
                    and np.all(np.linalg.norm(points + self.origin - support.center, axis=1) <= 4 * support.scale)):
                result += self.k * self._affine_source_surface(points, support, source)
                continue
            mesh = support.mesh.recentered()
            offset = support.mesh.vertices[0] - self.origin
            for i, x in enumerate(points):
                target = x - offset
                relative = target
                planes = support.equations
                outside = np.max(planes[:, :-1] @ relative + planes[:, -1]) > 1e-12 * support.scale
                pole = support.center - support.mesh.vertices[0] if outside else target
                for e in range(mesh.ne):
                    _, distance = mesh.closest(e, pole)
                    if distance < 1e-13 * mesh.scale and mesh.planar[e]:
                        continue  # r·n vanishes on this radial face
                    s, w = mesh.integration_rule(e, target if outside else pole, order=24,
                                                 level=max(2, mesh.boundary_de_level))
                    for start in range(0, len(s), 128):
                        end = start + 128
                        params = s[start:end]
                        _, jac, normal = mesh.geometry(e, params)
                        delta = mesh.separation(e, params, pole)
                        if self.d == 3 and not outside and isinstance(source, AffineFluidField):
                            # The radial integral of t^n exp(-a*t) is
                            # 1F1(n+1;n+2;-a)/(n+1), including at a=0.
                            length = np.linalg.norm(delta, axis=1)
                            a = self.shift * length
                            i0, i1, i2 = _radial_moments(a)
                            f0 = source((self.origin + x)[None])[0]
                            slope = delta @ source.gradient
                            angular = w[start:end] * jac * np.einsum("ij,ij->i", delta, normal)
                            if gradient:
                                factor = (i0 + a * i1) * f0 + (i1 + a * i2) * slope
                                result[i] += (angular * factor / (4 * np.pi * length**3)) @ delta
                            else:
                                result[i] += angular @ ((f0 * i1 + slope * i2) / (4 * np.pi * length))
                            continue
                        ray = delta[:, None, :] * radius[None, :, None]
                        separation = ray + (pole - target)
                        radii = np.linalg.norm(separation, axis=2)
                        val, deriv = _kernel(self.d, radii, self.length, self.shift)
                        xyz = ray + ((pole + offset) + self.origin)
                        data = _finite_vector(source(xyz.reshape(-1, self.d)), radii.size).reshape(radii.shape)
                        angular = w[start:end] * jac * np.einsum("ij,ij->i", delta, normal)
                        radial = data * (rw * radius**(self.d - 1))
                        if gradient:
                            factors = angular[:, None] * radial * (-deriv / radii)
                            result[i] += np.einsum("ij,ijk->k", factors, separation)
                        else:
                            result[i] += angular @ (radial * val).sum(axis=1)
        return result / self.k


@dataclass
class SeepageResult:
    head: tuple
    flux: tuple
    residual: float
    net_boundary_flux: tuple
    interface_flux_defect: tuple
    _operators: tuple
    _sources: tuple
    _vertical: np.ndarray
    _gamma_w: float
    _reference_head: tuple
    _reference_gradient: tuple

    @property
    def pressure(self):
        return tuple(self._gamma_w * (h - op.region.mesh.x @ self._vertical)
                     for h, op in zip(self.head, self._operators))

    def _head_at(self, region, local, *, backend="dense"):
        op = self._operators[region]
        ref = self._reference_head[region]
        gradient = self._reference_gradient[region]
        head_ref, flux_ref = op.reference_traces(ref, gradient)
        h, j = self.head[region] - head_ref, self.flux[region] - flux_ref
        if backend == "fmm":
            from .hydraulic_fmm import boundary_action
            layer = boundary_action(op,local,h,j/op.k,gradient=False)[0][:,0]
        elif backend in ("dense","auto"):
            double, single = op.boundary_rows(local)
            # Preserve the established Dense evaluation order for stored histories.
            return (op.reference_at(local, ref, gradient)[0] - double @ h - single @ j / op.k
                    + op.source_action(local, self._sources[region]))
        else:
            raise ValueError("Expected dense, fmm or auto hydraulic backend")
        return op.reference_at(local, ref, gradient)[0] - layer + op.source_action(local, self._sources[region])

    def evaluate(self, region, points, *, backend="dense"):
        """Return interior total head, pressure and vector Darcy flux."""
        op = self._operators[region]
        world = np.asarray(points, dtype=float)
        if world.ndim != 2 or world.shape[1] != op.d or not np.isfinite(world).all():
            raise ValueError("Finite interior points with matching dimension required")
        local = world - op.origin
        if any(min(op.mesh.closest(e, x)[1] for e in range(op.mesh.ne))
                <= 1e-12 * op.mesh.scale or not op.mesh.inside(x) for x in local):
            raise ValueError("Evaluation requires strictly interior points of the selected region")
        reference = self._reference_head[region]
        gradient = self._reference_gradient[region]
        head_ref, flux_ref = op.reference_traces(reference, gradient)
        h, j = self.head[region] - head_ref, self.flux[region] - flux_ref
        sources = self._sources[region]
        if backend == "fmm":
            from .hydraulic_fmm import boundary_action
            layer,_ = boundary_action(op,local,h,j/op.k)
            ref, grad = op.reference_at(local,reference,gradient)
            head = ref - layer[:,0] + op.source_action(local,sources)
            flux = op.k*(layer[:,1:]-grad-op.source_action(local,sources,gradient=True))
            return head,self._gamma_w*(head-world@self._vertical),flux
        head = self._head_at(region, local, backend=backend)
        double, single = op.boundary_rows(local, gradient=True)
        flux = np.einsum("ijk,j->ik", op.k * double, h) - op.k * op.reference_at(local, reference, gradient)[1]
        flux += np.einsum("ijk,j->ik", single, j) - op.k * op.source_action(local, sources, gradient=True)
        return head, self._gamma_w * (head - world @ self._vertical), flux


def _match_interface(ops,a,e,b,f,ia,ib):
    ma, mb = ops[a].region.mesh, ops[b].region.mesh
    if len(ia) != len(ib):
        raise ValueError("Matched interfaces require equal element order")
    scale = max(ma.element_length[e], mb.element_length[f])
    corners_a, corners_b = ma.curves[e], mb.curves[f]
    distances = np.linalg.norm(corners_a[:, None] - corners_b, axis=2)
    if np.max(distances.min(axis=1)) > 1e-9 * scale or len(set(distances.argmin(axis=1))) != len(corners_a):
        raise ValueError("Hydraulic interface geometry does not match")
    xa, xb = ma.x[ops[a].panel(e)], mb.x[ops[b].panel(f)]
    distances = np.linalg.norm(xa[:, None] - xb, axis=2)
    order = distances.argmin(axis=1)
    ib = ib[order]
    if (len(set(order)) != len(order) or np.max(distances.min(axis=1)) > 1e-9 * scale
            or np.max(np.abs(ma.normal[ops[a].panel(e)] + mb.normal[ops[b].panel(f)][order])) > 1e-8):
        raise ValueError("Hydraulic interface collocation or opposing normals do not match")
    return ib


def solve_seepage(regions, interfaces=(), *, gamma_w=9.81, vertical=None,
                  gauge_head=0.0, sources=None, _reference_head=None, _conserve_mass=False, _reference_gradient=None, _particular=None, kernel_cache=None, backend="dense"):
    """Solve head/pressure/outward-flux BCs; gauge each pure-Neumann component.

    Sources are per-region sequences of (SupportCell, vectorized source function).
    The gauge is the boundary-measure weighted mean head of each unanchored
    component. Compatibility is checked against independently integrated volume
    sources before imposing the gauge.
    """
    ops = tuple(_RegionOperator(region, kernel_cache) for region in regions)
    if _particular is not None:
        if len(_particular) != len(ops):
            raise ValueError("Specify a particular field per region")
        for op, fn in zip(ops, _particular):
            op.particular = fn
    if not ops or len({op.d for op in ops}) != 1:
        raise ValueError("At least one region of a common dimension is required")
    axis = _unit_vertical(ops[0].d, vertical)
    if not np.isfinite(gamma_w) or gamma_w <= 0 or not np.isfinite(gauge_head):
        raise ValueError("Positive finite water unit weight and finite gauge required")
    sources = tuple(tuple(items) for items in sources) if sources is not None else ((),) * len(ops)
    references = (0.,) * len(ops) if _reference_head is None else tuple(_reference_head)
    gradients = (tuple(np.zeros(op.d) for op in ops) if _reference_gradient is None
                 else tuple(_reference_gradient))
    if len(sources) != len(ops) or len(references) != len(ops) or len(gradients) != len(ops):
        raise ValueError("Sources must be supplied per region")
    if backend == "fmm":
        if _conserve_mass:
            raise ValueError("The constrained transient least-squares solve requires the dense backend")
        from .hydraulic_fmm import solve_boundary
        return solve_boundary(ops,interfaces,axis,gamma_w,sources,references,gradients,gauge_head)
    if backend not in ("dense","auto"):
        raise ValueError("Unknown hydraulic boundary backend")
    offsets = np.r_[0, np.cumsum([len(op.mesh.x) for op in ops])]
    count = offsets[-1]
    matrix = np.zeros((count, 2 * count))
    source_rhs = np.zeros(count)
    area = np.concatenate([op.area for op in ops])
    boundary_rows, prescribed, covered = [], [], set()
    connected = [set() for op in ops]
    anchored = {i for i, op in enumerate(ops) if op.shift > 0}

    def indices(region, panel):
        if not 0 <= region < len(ops) or not 0 <= panel < ops[region].mesh.ne:
            raise ValueError("Invalid hydraulic region or panel index")
        if (region, panel) in covered:
            raise ValueError("Hydraulic panel assigned more than once")
        covered.add((region, panel))
        cols = ops[region].panel(panel)
        return offsets[region] + np.arange(cols.start, cols.stop)

    def condition(cols, coeffs, rhs):
        row = np.zeros(2 * count)
        row[cols] = coeffs
        boundary_rows.append(row)
        prescribed.append(rhs)

    for r, op in enumerate(ops):
        rows = slice(offsets[r], offsets[r + 1])
        double, single = op.boundary_rows(op.mesh.x, collocate=True)
        matrix[rows, rows] = double
        matrix[rows, count + offsets[r]:count + offsets[r + 1]] = single / op.k
        head_ref, flux_ref = op.reference_traces(references[r], gradients[r])
        source_rhs[rows] = op.source_action(op.mesh.x, sources[r]) + double @ head_ref + single @ flux_ref / op.k
        for panel, (kind, value) in op.region.boundary.items():
            ids = indices(r, panel)
            xyz = op.region.mesh.x[op.panel(panel)]
            data = value(xyz) if callable(value) else np.full(len(ids), value)
            data = _finite_vector(data, len(ids))
            if kind == "pressure":
                data = data / gamma_w + xyz @ axis
            if kind in ("head", "pressure"):
                anchored.add(r)
            elif kind == "flux":
                ids = ids + count
            else:
                raise ValueError("Hydraulic BC must be head, pressure or outward flux")
            for i, v in zip(ids, data):
                condition([i], [1], v)

    pairs = []
    for pair in interfaces:
        a, e = pair.first
        b, f = pair.second
        if a == b:
            raise ValueError("Interface requires distinct regions")
        ia, ib = indices(a, e), indices(b, f)
        ib = _match_interface(ops,a,e,b,f,ia,ib)
        connected[a].add(b)
        connected[b].add(a)
        pairs.append((ia, ib))
        for i, j in zip(ia, ib):
            condition([i, j], [1, -1], 0)
            condition([count + i, count + j], [1, 1], 0)
    if len(covered) != sum(op.mesh.ne for op in ops):
        raise ValueError("Every hydraulic panel needs a BC or an interface")

    pending = set(range(len(ops)))
    while pending:
        component = {pending.pop()}
        frontier = list(component)
        while frontier:
            new = connected[frontier.pop()] & pending
            frontier.extend(new)
            pending -= new
            component |= new
        if component & anchored:
            continue
        nodes = np.concatenate([np.arange(offsets[i], offsets[i + 1]) for i in sorted(component)])
        external = [area[cols[0]] * value
                    for row, value in zip(boundary_rows, prescribed)
                    if len(cols := np.flatnonzero(row[count:])) == 1 and cols[0] in nodes]
        production = [_cell_integral(cell, source) for i in component for cell, source in sources[i]]
        if abs(sum(external) - sum(production)) > 1e-12 + 1e-10 * (
                sum(abs(q) for q in external) + sum(abs(q) for q in production)):
            raise ValueError("Incompatible pure-Neumann boundary flux")
        condition(nodes, area[nodes] / sum(area[nodes]), gauge_head)

    system = np.vstack([matrix, boundary_rows])
    rhs = np.r_[source_rhs, prescribed]
    # Equilibrate unknown columns and rows before the small dense solve.
    scale = np.max(np.abs(system), axis=0)
    if np.any(scale == 0):
        raise ValueError("Unconstrained hydraulic unknown")
    system = system / scale
    row_scale = np.max(np.abs(system), axis=1)
    scaled = system / row_scale[:, None]
    scaled_rhs = rhs / row_scale
    if _conserve_mass:
        constraints, targets = [], []
        for i, op in enumerate(ops):
            rate = op.region.storage_rate
            if rate == 0:
                continue
            row = np.zeros(2 * count)
            heads = slice(offsets[i], offsets[i + 1])
            fluxes = slice(count + offsets[i], count + offsets[i + 1])
            row[fluxes] = op.area
            target = 0.
            head_ref, flux_ref = op.reference_traces(references[i], gradients[i])
            if op.particular is not None:
                target = op.area @ flux_ref
            # Insert the interior BEM head representation into the integrated
            # physical equation. Keep *all* pointwise BIEs in the least squares
            # objective, with physical BCs and the mass equation as constraints.
            for cell, source in sources[i]:
                for world, weights in _volume_rule(cell, MASS_QUADRATURE_ORDER):
                    local = world - op.origin
                    double, single = op.boundary_rows(local)
                    row[heads] -= rate * (weights @ double)
                    row[fluxes] -= rate * (weights @ single) / op.k
                    particular = op.source_action(local, sources[i])
                    target += weights @ (source(world) - rate *
                                         (particular + double @ head_ref + single @ flux_ref / op.k))
            row /= scale
            norm = np.linalg.norm(row)
            if not np.isfinite(norm) or norm == 0:
                raise ValueError("Degenerate integrated hydraulic equation")
            constraints.append(row / norm)
            targets.append(target / norm)
        if not constraints:
            raise ValueError("Integrated transient mass constraint requires positive storage")
        exact = np.vstack((scaled[count:], constraints))
        exact_rhs = np.r_[scaled_rhs[count:], targets]
        _, _, _, x, info = dgglse(scaled[:count], exact, scaled_rhs[:count], exact_rhs)
        if info or not np.isfinite(x).all():
            raise ValueError("Singular mass-constrained hydraulic boundary system")
    elif scaled.shape[0] == scaled.shape[1]:
        x = _solve(scaled, scaled_rhs)
    else:
        x, _, rank, _ = np.linalg.lstsq(scaled, scaled_rhs, rcond=None)
        if rank < len(x):
            raise ValueError("Hydraulic gauge did not remove all null modes")
    data = x / scale
    residual = float(np.max(np.abs(scaled @ x - scaled_rhs)) / max(1., np.max(np.abs(scaled_rhs))))
    if not np.isfinite(residual) or residual > 1e-8:
        raise RuntimeError(f"Hydraulic boundary residual exceeds 1e-8: {residual:.6g}")
    head = tuple(np.split(data[:count], offsets[1:-1]))
    flux = tuple(np.split(data[count:], offsets[1:-1]))
    return SeepageResult(head, flux, residual, tuple(float(op.area @ j) for op, j in zip(ops, flux)),
                         tuple(float(area[i] @ data[count + i] + area[j] @ data[count + j])
                               for i, j in pairs), ops, sources, axis, gamma_w, references, gradients)
