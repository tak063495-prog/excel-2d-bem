"""Spherical-symmetry BEM for a homogeneous drained sphere under uniform traction.

The angular integrals of the 3-D Yukawa single-layer potential are evaluated
analytically. Only the radial history is discretized. Pressure is excess
pressure about a hydrostatically equilibrated initial state.
"""

import numpy as np
from scipy.linalg import lu_factor, lu_solve


class DrainedSphere:
    def __init__(self, radius, divisions, dt, mobility, storage, alpha, bulk, shear):
        if (
            not isinstance(divisions, int)
            or divisions < 2
            or not np.isfinite(
                [radius, dt, mobility, storage, alpha, bulk, shear]
            ).all()
            or min(radius, dt, mobility, storage, bulk, shear) <= 0
            or not 0 <= alpha <= 1
        ):
            raise ValueError(
                "Finite positive material and discretization parameters required"
            )
        self.radius, self.dt = radius, dt
        self.bulk, self.shear, self.alpha = bulk, shear, alpha
        self.H = bulk + 4 * shear / 3
        self.local = storage + alpha**2 / self.H
        self.nonlocal_storage = 4 * shear * alpha**2 / (3 * self.H * bulk)
        self.grid = np.linspace(0, radius, divisions + 1)
        dx = radius / divisions
        shift = np.sqrt(self.local / (mobility * dt))
        theta, weights = np.polynomial.legendre.leggauss(12)
        radii = (self.grid[:-1, None] + (theta + 1) * dx / 2).ravel()
        volume = (3 / radius**3) * radii**2 * np.tile(weights * dx / 2, divisions)
        basis = self._basis(radii)
        self.average = volume @ basis

        def free_row(r):
            # Split at the target to integrate both smooth sides of the cusp.
            ends = np.unique(np.r_[self.grid, r])
            half = np.diff(ends) / 2
            s = (ends[:-1, None] + half[:, None] * (theta + 1)).ravel()
            w = (half[:, None] * weights).ravel()
            if r == 0:
                kernel = shift**2 * s * np.exp(-shift * s)
            else:
                kernel = (
                    shift
                    * s
                    / (2 * r)
                    * np.exp(-shift * abs(r - s))
                    * (-np.expm1(-2 * shift * np.minimum(r, s)))
                )
            idx = np.clip(
                np.searchsorted(self.grid, s, side="right") - 1, 0, divisions - 1
            )
            right = (s - self.grid[idx]) / dx
            return np.bincount(
                idx, weights=w * kernel * (1 - right), minlength=divisions + 1
            ) + np.bincount(
                idx + 1, weights=w * kernel * right, minlength=divisions + 1
            )

        boundary = free_row(radius)

        def constrained_rows(rs):
            rows = np.array([free_row(r) for r in rs])
            factor = np.empty(len(rs))
            nonzero = rs > 0
            r = rs[nonzero]
            denom = -np.expm1(-2 * shift * radius)
            factor[nonzero] = (
                radius
                / r
                * np.exp(shift * (r - radius))
                * (-np.expm1(-2 * shift * r))
                / denom
            )
            factor[~nonzero] = 2 * shift * radius * np.exp(-shift * radius) / denom
            return rows - factor[:, None] * boundary

        sampled = constrained_rows(radii)
        mean = volume @ sampled
        # Weighted L2 projection with prescribed surface pressure and exact
        # shell mean. The independent discharge is the boundary normal trace.
        interior = basis[:, :-1]
        mass = interior.T @ (volume[:, None] * interior)
        factor = lu_factor(mass)
        projected = lu_solve(factor, interior.T @ (volume[:, None] * sampled))
        correction = lu_solve(factor, self.average[:-1])
        projected += np.outer(
            correction / (self.average[:-1] @ correction),
            mean - self.average[:-1] @ projected,
        )
        self.response = np.vstack((projected, np.zeros(divisions + 1)))
        self.outflow = (
            4
            * np.pi
            * radius**2
            * mobility
            * shift
            * (1 + 1 / np.tanh(shift * radius))
            * boundary
        )
        self.ones = np.ones_like(self.grid)
        self.ratio = self.nonlocal_storage / self.local
        self.factor = lu_factor(
            np.eye(len(self.grid))
            + self.ratio * np.outer(self.response @ self.ones, self.average)
        )

    def _basis(self, r):
        indices = np.clip(
            np.searchsorted(self.grid, r, side="right") - 1, 0, len(self.grid) - 2
        )
        fraction = (r - self.grid[indices]) / (self.grid[1] - self.grid[0])
        result = np.zeros((len(r), len(self.grid)))
        result[np.arange(len(r)), indices] = 1 - fraction
        result[np.arange(len(r)), indices + 1] = fraction
        return result

    def displacement_operator(self, radii):
        """Radial displacement at the requested radii, per pressure DOF and load."""
        radii = np.asarray(radii, dtype=float)
        if (
            radii.ndim != 1
            or not np.isfinite(radii).all()
            or np.any((radii < 0) | (radii > self.radius))
        ):
            raise ValueError("Evaluation radii must lie inside the sphere")
        rows = []
        theta, weights = np.polynomial.legendre.leggauss(3)
        for r in radii:
            row = np.zeros(len(self.grid))
            if r > 0:
                knots = np.r_[self.grid[self.grid < r], r]
                half = np.diff(knots) / 2
                points = (knots[:-1, None] + half[:, None] * (theta + 1)).ravel()
                integ = ((half[:, None] * weights).ravel() * points**2) @ self._basis(
                    points
                )
                row = (
                    self.alpha
                    / self.H
                    * (
                        integ / r**2
                        + 4 * self.shear * r / (9 * self.bulk) * self.average
                    )
                )
            rows.append(row)
        return np.array(rows), -radii / (3 * self.bulk)

    def initial_pressure(self, load):
        return (
            self.alpha
            * load
            / (self.bulk * (self.local + self.nonlocal_storage))
            * self.ones
        )

    def settlement(self, pressure, load):
        return (
            self.radius
            * (load - self.alpha * (self.average @ pressure))
            / (3 * self.bulk)
        )

    def advance(self, pressure):
        """Return projected pressure, outward discharge and independent mass ledger."""
        pressure = np.asarray(pressure, dtype=float)
        if pressure.shape != self.grid.shape or not np.isfinite(pressure).all():
            raise ValueError("Finite pressure history on all radial knots required")
        effective = pressure + self.ratio * (self.average @ pressure)
        updated = lu_solve(self.factor, self.response @ effective)
        discharge = self.outflow @ (effective - self.ratio * (self.average @ updated))
        storage = (
            (4 * np.pi * self.radius**3 / 3)
            * (self.local + self.nonlocal_storage)
            * (self.average @ (updated - pressure))
        )
        drained = self.dt * discharge
        residual = storage + drained
        relative = abs(residual) / max(1e-9, abs(storage) + abs(drained))
        if not np.isfinite(relative) or relative > 1e-7:
            raise RuntimeError(
                f"Spherical increment rejected by independent mass ledger: {relative}"
            )
        return (
            updated,
            discharge,
            dict(
                residual=residual,
                relative=relative,
                storage=storage,
                outflow=drained,
            ),
        )
