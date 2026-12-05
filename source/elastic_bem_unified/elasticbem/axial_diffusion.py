"""Particular head for a BE history that varies along one spatial direction."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import hyp1f1


class AxialHeadHistory:
    """Cubic-spline total head along a unit axis, with explicit world origin."""

    def __init__(self, axis, origin, spline, *, gamma_w=9.81, vertical=None):
        self.axis = np.array(axis, dtype=float, copy=True)
        self.origin = np.array(origin, dtype=float, copy=True)
        if self.axis.shape not in ((2,), (3,)) or self.origin.shape != self.axis.shape:
            raise ValueError("Matching 2D or 3D history axis and origin required")
        self.vertical = np.array(np.eye(len(self.axis))[-1] if vertical is None else vertical,
                                 dtype=float, copy=True)
        if (self.vertical.shape != self.axis.shape or not np.isfinite(self.origin).all()
                or not np.isclose(np.linalg.norm(self.axis), 1., atol=1e-12, rtol=0)
                or not np.isclose(np.linalg.norm(self.vertical), 1., atol=1e-12, rtol=0)
                or not np.isfinite(gamma_w) or gamma_w <= 0):
            raise ValueError("Finite origin, unit directions and positive water weight required")
        if not isinstance(spline, CubicSpline) or spline.c.ndim != 2:
            raise ValueError("A scalar cubic spline is required")
        self.gamma_w = float(gamma_w)
        self.spline = spline

    def __call__(self, points):
        values = self.spline((points - self.origin) @ self.axis)
        return self.gamma_w * (values - points @ self.vertical)


class AxialParticular:
    """Convolution of each history polynomial with the 1D screened Green function.

    Linear continuation of each endpoint defines the whole-line particular field. The
    physical boundary data are applied to the sum of this field and the 2D/3D
    homogeneous BEM field.
    """

    def __init__(self, history, conductivity, rate):
        self.history = history
        self.conductivity = conductivity
        self.rate = rate
        self.shift = np.sqrt(rate / conductivity)

        knots = history.spline.x
        widths = np.diff(knots)
        coefficients = history.spline.c
        to_right = self._integral(coefficients, widths, widths, -1)
        to_left = self._integral(coefficients, np.zeros_like(widths), widths, 1)
        decay = np.exp(-self.shift * widths)
        self.left = np.zeros(len(knots))
        self.right = np.zeros(len(knots))
        self.end_values = history.spline(knots[[0, -1]])
        self.end_slopes = history.spline(knots[[0, -1]], 1)
        self.left[0] = self.end_values[0] / self.shift - self.end_slopes[0] / self.shift**2
        self.right[-1] = self.end_values[1] / self.shift + self.end_slopes[1] / self.shift**2
        for i in range(len(widths)):
            self.left[i + 1] = decay[i] * self.left[i] + to_right[i]
            j = len(widths) - 1 - i
            self.right[j] = decay[j] * self.right[j + 1] + to_left[j]

    def _integral(self, coefficients, offset, length, direction):
        c3, c2, c1, c0 = coefficients
        polynomial = (
            ((c3 * offset + c2) * offset + c1) * offset + c0,
            direction * ((3 * c3 * offset + 2 * c2) * offset + c1),
            3 * c3 * offset + c2, direction * c3)
        result = np.zeros_like(length)
        for n, coefficient in enumerate(polynomial):
            moment = hyp1f1(n + 1, n + 2, -self.shift * length) / (n + 1)
            result += coefficient * length**(n + 1) * moment
        return result

    def __call__(self, points):
        history = self.history
        s, inverse = np.unique((points - history.origin) @ history.axis, return_inverse=True)
        knots = history.spline.x
        z = np.clip(s, knots[0], knots[-1])
        panel = np.clip(np.searchsorted(knots, z, side="right") - 1, 0, len(knots) - 2)
        dl = z - knots[panel]
        dr = knots[panel + 1] - z
        coefficients = history.spline.c[:, panel]
        left = np.exp(-self.shift * dl) * self.left[panel] + self._integral(coefficients, dl, dl, -1)
        right = np.exp(-self.shift * dr) * self.right[panel + 1] + self._integral(coefficients, dl, dr, 1)
        scale = self.rate / (2 * self.conductivity)
        head = scale / self.shift * (left + right)
        derivative = scale * (right - left)
        for end, sign in ((0, 1), (-1, -1)):
            distance = s - knots[end]
            exterior = sign * distance < 0
            if np.any(exterior):
                delta = distance[exterior]
                correction = (head[exterior] - self.end_values[end]) * np.exp(sign * self.shift * delta)
                head[exterior] = self.end_values[end] + self.end_slopes[end] * delta + correction
                derivative[exterior] = self.end_slopes[end] + sign * self.shift * correction
        return head[inverse], derivative[inverse, None] * history.axis


class LayeredAffineParticular:
    """Whole-space screened response of adjoining slabs with affine forcing."""

    @classmethod
    def from_partition(cls, terms, conductivity, rate, tolerance):
        dimension = terms[0][0].dimension
        for direction in range(dimension):
            intervals = sorted(
                ((min(cell.vertices[:, direction]), max(cell.vertices[:, direction]), field)
                 for cell, field in terms), key=lambda row: row[0])
            if all(abs(a[1] - b[0]) <= tolerance for a, b in zip(intervals, intervals[1:])):
                return cls(intervals, direction, conductivity, rate)
        return None

    def __init__(self, intervals, direction, conductivity, rate):
        self.base = intervals[0][2]
        self.direction = direction
        self.rate = rate
        self.shift = np.sqrt(rate / conductivity)
        self.interfaces = []
        for (_, end, before), (_, _, after) in zip(intervals, intervals[1:]):
            self.interfaces.append((end, before, after))

    def __call__(self, points):
        head = self.base(points).copy()
        grad = np.broadcast_to(self.base.gradient, points.shape).copy()
        d = self.direction
        for boundary, before, after in self.interfaces:
            distance = points[:, d] - boundary
            slopes = after.gradient - before.gradient
            face = points.copy()
            face[:, d] = boundary
            jump = after(face) - before(face)
            decay = .5 * np.exp(-self.shift * abs(distance))
            # Convolutions of a step and a ramp with the normalized screened kernel.
            step = np.where(distance >= 0, 1 - decay, decay)
            ramp = np.maximum(distance, 0) + decay / self.shift
            head += jump * step + slopes[d] * ramp
            grad += step[:, None] * slopes
            grad[:, d] += self.shift * decay * jump
        return head / self.rate, grad / self.rate


class SlabBoundaryCorrection:
    """Homogeneous screened modes fitted to prescribed boundary traces."""

    def __init__(self, particular, region, reference, gamma_w, vertical):
        self.particular = particular
        self.direction = particular.direction
        self.shift = particular.shift
        self.lower = region.mesh.vertices[:,self.direction].min()
        self.upper = region.mesh.vertices[:,self.direction].max()
        self.midpoint = region.mesh.vertices.mean(axis=0)
        self.transverse = np.flatnonzero(np.arange(len(vertical)) != self.direction)
        mesh = region.mesh
        basis, gradients = self.modes(mesh.x)
        head, gradient = particular(mesh.x)
        rows, rhs = [], []
        for panel, (kind, prescribed) in region.boundary.items():
            ids = slice(panel*mesh.nfield,(panel+1)*mesh.nfield)
            points = mesh.x[ids]
            data = prescribed(points) if callable(prescribed) else np.full(len(points),prescribed)
            if kind == "flux":
                normal = mesh.normal[ids]
                rows.extend(-np.einsum("nmd,nd->nm", gradients[ids],normal)/self.shift)
                rhs.extend((data/region.conductivity+np.sum(gradient[ids]*normal,axis=1))/self.shift)
            elif kind in ("pressure","head"):
                rows.extend(basis[ids])
                if kind == "pressure":
                    data = data/gamma_w + points@vertical
                rhs.extend(data-head[ids]-reference)
        self.coefficients = (np.linalg.lstsq(rows,rhs,rcond=1e-12)[0] if rows
                             else np.zeros(basis.shape[1]))

    def modes(self, points):
        x = points[:,self.direction]
        modes, gradients = [], []
        for sign, end in ((-1,self.lower),(1,self.upper)):
            decay = np.exp(sign*self.shift*(x-end))
            for transverse in [None,*self.transverse]:
                value = decay if transverse is None else decay*(points[:,transverse]-self.midpoint[transverse])
                gradient = np.zeros_like(points)
                gradient[:,self.direction] = sign*self.shift*value
                if transverse is not None:
                    gradient[:,transverse] = decay
                modes.append(value)
                gradients.append(gradient)
        return np.column_stack(modes), np.stack(gradients,axis=1)

    def __call__(self, points):
        head, grad = self.particular(points)
        modes, gradients = self.modes(points)
        return head+modes@self.coefficients, grad+np.einsum("nmd,m->nd",gradients,self.coefficients)
