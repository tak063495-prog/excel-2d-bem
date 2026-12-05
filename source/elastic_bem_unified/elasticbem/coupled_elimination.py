"""Fixed dense u–p operator condensation for plastic eigenstress iterations."""
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.linalg import LinAlgWarning, lu_factor, lu_solve


def factor(matrix):
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        try:
            return lu_factor(matrix)
        except LinAlgWarning as error:
            raise ValueError("Singular fixed coupled operator") from error


def _real_array(values):
    if np.iscomplexobj(values):
        raise ValueError("Coupled operators and data must be real")
    array = np.array(values, dtype=float, copy=True)
    if not np.all(np.isfinite(array)):
        raise ValueError("Coupled operators and data must be finite")
    array.setflags(write=False)
    return array


@dataclass(frozen=True)
class RecoveredCoupling:
    state: np.ndarray
    observation: np.ndarray
    residual: float


class CoupledElimination:
    """Condense B y = b + Q P, with physical observation z = L y + R P.

    Matrices belong to one discretization and one dt. Q includes any plastic
    correction required by the chosen mass-equation variables. R includes
    local stress terms. The caller owns constitutive trials and accepted
    histories. A new instance is required for any operator change.
    """

    def __init__(self, block, plastic_source, observation, local):
        self._block, self._source, self._observation, self._local = map(
            _real_array, (block, plastic_source, observation, local))
        B, Q, L, R = self._block, self._source, self._observation, self._local
        if (B.ndim != 2 or not B.shape[0] or B.shape[0] != B.shape[1]
                or Q.ndim != 2 or Q.shape[0] != B.shape[0]
                or L.ndim != 2 or L.shape[1] != B.shape[0]
                or R.shape != (L.shape[0], Q.shape[1])):
            raise ValueError("Incompatible B, Q, L and R dimensions")
        self._factor = factor(B)
        self._response = lu_solve(self._factor, Q)
        self._tangent = L @ self._response + R

    def history_observation(self, rhs):
        """Observation intercept for the current time step and external data."""
        return self._observation @ lu_solve(self._factor, self._rhs(rhs))

    def _rhs(self, rhs):
        array = _real_array(rhs)
        if array.shape != (self._block.shape[0],):
            raise ValueError("One history/load right-hand side is required")
        return array

    def _plastic(self, plastic):
        array = _real_array(plastic)
        if array.shape != (self._source.shape[1],):
            raise ValueError("Plastic eigenstress must match the source degrees of freedom")
        return array

    def action(self, direction):
        """Return the exact reduced directional action (L B^-1 Q + R) direction."""
        return self._tangent @ self._plastic(direction)

    def recover(self, rhs, plastic):
        vector, source = self._rhs(rhs), self._plastic(plastic)
        state = lu_solve(self._factor, vector) + self._response @ source
        forcing = vector + self._source @ source
        product = self._block @ state
        residual = np.linalg.norm(product-forcing) / max(
            1e-12, np.linalg.norm(forcing), np.linalg.norm(product))
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError(f"Recovered coupled equilibrium rejected at residual {residual}")
        return RecoveredCoupling(state, self._observation @ state + self._local @ source,
                                 float(residual))
