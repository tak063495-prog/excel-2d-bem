"""Local small-strain Biot / Exact MC updates about an accepted material state."""

from dataclasses import dataclass, replace
from enum import Enum
import numpy as np
from .constitutive_mc import MCParameters, PlasticState, commit_trial, integrate


class Drainage(Enum):
    FROZEN = "frozen_pressure"
    UNDRAINED = "undrained_increment"
    DRAINED = "drained_equilibrium"


@dataclass(frozen=True)
class BiotPoint:
    mechanical: PlasticState
    pressure: float  # kPa, compression positive

    def __post_init__(self):
        if not isinstance(self.mechanical, PlasticState) or not np.isfinite(
            self.pressure
        ):
            raise ValueError(
                "An accepted mechanical history and finite pressure are required"
            )

    def total_stress(self, alpha):
        return self.mechanical.stress - alpha * self.pressure * np.eye(3)


@dataclass(frozen=True)
class PointIncrement:
    state: BiotPoint
    fluid_content_change: float
    lateral_residual: float
    iterations: int


def triaxial_increment(
    parent,
    material,
    alpha,
    storage,
    axial_strain,
    lateral_total_stress,
    drainage,
    *,
    equilibrium_pressure=None,
    max_iterations=40
):
    """Prescribe total axial strain and equal lateral total tractions (tension positive).

    The closed specimen has zero outflow and zero source. For drained conditions the
    caller supplies equilibrated pore pressure. Fluid content is per reference volume.
    """
    if (
        not isinstance(drainage, Drainage)
        or not np.isfinite([alpha, storage, axial_strain, lateral_total_stress]).all()
        or not 0 <= alpha <= 1
        or storage < 0
        or max_iterations < 1
    ):
        raise ValueError("Invalid Biot material or triaxial increment")
    if drainage is Drainage.DRAINED:
        if equilibrium_pressure is None or not np.isfinite(equilibrium_pressure):
            raise ValueError("Specify equilibrated pressure for a drained increment")
    elif equilibrium_pressure is not None:
        raise ValueError("Equilibrated pressure applies only to drained increments")
    if drainage is Drainage.UNDRAINED and storage == 0:
        raise ValueError(
            "Closed zero-storage pressure requires a mixed constraint solve"
        )
    old = parent.mechanical
    for field in (old.strain, old.stress, old.plastic_strain):
        if not np.allclose(field, np.diag(np.diag(field))) or not np.isclose(
            field[0, 0], field[1, 1]
        ):
            raise ValueError("An axisymmetric triaxial parent state is required")
    radial = old.strain[0, 0]
    for iteration in range(1, max_iterations + 1):
        strain = np.diag([radial, radial, axial_strain])
        dv = np.trace(strain - old.strain)
        pressure = parent.pressure
        if drainage is Drainage.DRAINED:
            pressure = equilibrium_pressure
        elif drainage is Drainage.UNDRAINED:
            pressure -= alpha * dv / storage
        trial = integrate(strain, material, old)
        residual = trial.state.stress[0, 0] - alpha * pressure - lateral_total_stress
        scale = max(
            1.0,
            abs(lateral_total_stress),
            abs(trial.state.stress[0, 0]),
            abs(alpha * pressure),
        )
        if abs(residual) <= 1e-10 * scale:
            state = BiotPoint(commit_trial(old, trial), float(pressure))
            content = alpha * dv + storage * (pressure - parent.pressure)
            return PointIncrement(
                state, float(content), float(abs(residual) / scale), iteration
            )
        stiffness = trial.tangent[0, 0] + trial.tangent[0, 1]
        if drainage is Drainage.UNDRAINED:
            stiffness += 2 * alpha**2 / storage
        if not np.isfinite(stiffness) or abs(stiffness) < 1e-14 * material.E:
            break
        radial -= residual / stiffness
    raise RuntimeError("Triaxial increment rejected at lateral equilibrium")


def strength_trial(accepted, material, factor):
    """Fork an accepted point and reduce c, tan(phi) and tan(psi) by F."""
    if not isinstance(material, MCParameters) or not np.isfinite(factor) or factor <= 0:
        raise ValueError("Strength reduction requires a finite positive factor")

    def angle(degrees):
        return np.rad2deg(np.arctan(np.tan(np.deg2rad(degrees)) / factor))

    parameters = replace(
        material,
        c=material.c / factor,
        phi_deg=angle(material.phi_deg),
        psi_deg=angle(material.psi_deg),
    )
    copied = PlasticState.from_dict(accepted.mechanical.to_dict())
    return BiotPoint(copied, accepted.pressure), parameters


def confined_column_increment(
    parent,
    material,
    alpha,
    storage,
    axial_total_stress,
    drain_pressure,
    conductance,
    dt,
):
    """Unit-volume confined specimen with a lumped linear drain, backward Euler.

    Lateral strain stays fixed. Conductance is per unit volume per kPa per second.
    The returned fluid-content change plus integrated outward flow is zero.
    """
    if (
        not np.isfinite(
            [alpha, storage, axial_total_stress, drain_pressure, conductance, dt]
        ).all()
        or not 0 <= alpha <= 1
        or min(storage, conductance) < 0
        or dt <= 0
        or storage + dt * conductance <= 0
    ):
        raise ValueError("Invalid confined-column material, drain or time step")
    old = parent.mechanical
    strain = old.strain.copy()
    capacity = storage + dt * conductance
    for iteration in range(1, 41):
        delta = strain[2, 2] - old.strain[2, 2]
        pressure = (
            parent.pressure
            + (dt * conductance * (drain_pressure - parent.pressure) - alpha * delta)
            / capacity
        )
        trial = integrate(strain, material, old)
        residual = trial.state.stress[2, 2] - alpha * pressure - axial_total_stress
        scale = max(1.0, abs(axial_total_stress), abs(trial.state.stress[2, 2]))
        if abs(residual) <= 1e-10 * scale:
            content = alpha * delta + storage * (pressure - parent.pressure)
            outflow = dt * conductance * (pressure - drain_pressure)
            if abs(content + outflow) > 1e-7 * max(
                1e-9,
                abs(alpha * delta)
                + abs(storage * (pressure - parent.pressure))
                + abs(outflow),
            ):
                raise RuntimeError("Confined-column increment rejected by mass balance")
            state = BiotPoint(commit_trial(old, trial), pressure)
            return state, outflow, iteration
        stiffness = trial.tangent[2, 2] + alpha**2 / capacity
        if abs(stiffness) < 1e-14 * material.E:
            break
        strain[2, 2] -= residual / stiffness
    raise RuntimeError("Confined-column increment rejected at axial equilibrium")
