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
