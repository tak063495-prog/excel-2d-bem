"""Independent principal-stress oracle for strain-controlled compression."""

import json
import sys
from pathlib import Path
import numpy as np
from elasticbem.biot_material import (
    BiotPoint,
    Drainage,
    strength_trial,
    triaxial_increment,
)
from elasticbem.constitutive_mc import MCParameters, PlasticState

ALPHA, STORAGE, P0 = 0.8, 0.002, 10.0
LATERAL = -50.0 - ALPHA * P0


def initial(material):
    strain = np.eye(3) * (-50 * (1 - 2 * material.nu) / material.E)
    return BiotPoint(PlasticState(strain=strain, stress=-50 * np.eye(3)), P0)


def oracle(material, eps_z, closed):
    """Solve lateral equilibrium, fluid content and MC yield in principal axes."""
    elastic = (
        material.E
        / (1 + material.nu)
        * (np.eye(3) + material.nu / (1 - 2 * material.nu) * np.ones((3, 3)))
    )
    phi = np.sin(np.deg2rad(material.phi_deg))
    psi = np.sin(np.deg2rad(material.psi_deg))
    flow = np.array([(1 + psi) / 2, (1 + psi) / 2, -(1 - psi)])
    yield_normal = np.array([1 + phi, 0.0, -(1 - phi)])
    initial_trace = np.trace(initial(material).mechanical.strain)

    def equations(x, plastic):
        radial, pressure, lam = x
        strain = np.array([radial, radial, eps_z])
        effective = elastic @ (strain - lam * flow)
        fluid = (
            ALPHA * (sum(strain) - initial_trace) + STORAGE * (pressure - P0)
            if closed
            else pressure - P0
        )
        return np.array(
            [
                effective[0] - ALPHA * pressure - LATERAL,
                fluid,
                yield_normal @ effective - material.intercept if plastic else lam,
            ]
        )

    for plastic in (False, True):
        base = equations(np.zeros(3), plastic)
        x = np.linalg.solve(
            np.column_stack([equations(v, plastic) - base for v in np.eye(3)]), -base
        )
        if plastic or equations(x, True)[2] <= 1e-9:
            radial, p, lam = x
            strain = np.array([radial, radial, eps_z])
            return p, elastic @ (strain - lam * flow), lam * flow


def verify():
    rows = []
    for c, psi in ((10.0, 30.0), (10.0, 5.0), (0.0, 0.0)):
        material = MCParameters(c=c, phi_deg=30.0, psi_deg=psi)
        for drainage in (Drainage.DRAINED, Drainage.UNDRAINED):
            parent = initial(material)
            start = parent.mechanical.strain[2, 2]
            checkpoints = [parent]
            err = mass = 0.0
            for j in range(1, 25):
                eps = start - 0.015 * j / 24
                kwargs = (
                    dict(equilibrium_pressure=P0)
                    if drainage is Drainage.DRAINED
                    else {}
                )
                step = triaxial_increment(
                    parent, material, ALPHA, STORAGE, eps, LATERAL, drainage, **kwargs
                )
                p, s, ep = oracle(material, eps, drainage is Drainage.UNDRAINED)
                new = step.state
                err = max(
                    err,
                    abs(new.pressure - p) / max(1.0, abs(p)),
                    np.linalg.norm(np.diag(new.mechanical.stress) - s)
                    / np.linalg.norm(s),
                    np.linalg.norm(np.diag(new.mechanical.plastic_strain) - ep)
                    / max(1e-6, np.linalg.norm(ep)),
                    step.lateral_residual,
                )
                if drainage is Drainage.UNDRAINED:
                    mass = max(
                        mass,
                        abs(step.fluid_content_change)
                        / max(
                            1e-9,
                            abs(STORAGE * (new.pressure - parent.pressure))
                            + abs(
                                ALPHA
                                * np.trace(
                                    new.mechanical.strain - parent.mechanical.strain
                                )
                            ),
                        ),
                    )
                parent = new
                if j in (12, 24):
                    checkpoints.append(new)
            assert (
                parent.mechanical.equivalent_plastic_strain > 0
                and err < 1e-8
                and mass < 1e-7
            ), (err, mass)
            rows.append(
                dict(c=c, psi=psi, mode=drainage.value, steps=24, error=err, mass=mass)
            )
    # Use all three copied states of the final closed compression history.
    branches = []
    for accepted in checkpoints:
        fingerprint = accepted.mechanical.fingerprint()
        for mode in Drainage:
            fork, reduced = strength_trial(accepted, material, 1.05)
            assert not np.shares_memory(
                fork.mechanical.plastic_strain, accepted.mechanical.plastic_strain
            )
            np.testing.assert_allclose(
                np.tan(np.deg2rad(reduced.phi_deg)),
                np.tan(np.deg2rad(material.phi_deg)) / 1.05,
            )
            kwargs = (
                dict(equilibrium_pressure=P0 - 1) if mode is Drainage.DRAINED else {}
            )
            step = triaxial_increment(
                fork,
                reduced,
                ALPHA,
                STORAGE,
                fork.mechanical.strain[2, 2] - 0.0002,
                LATERAL,
                mode,
                **kwargs
            )
            if mode is Drainage.FROZEN:
                assert step.state.pressure == accepted.pressure
            elif mode is Drainage.DRAINED:
                assert step.state.pressure == P0 - 1
            else:
                assert abs(step.fluid_content_change) < 1e-12
            assert accepted.mechanical.fingerprint() == fingerprint
            branches.append(
                dict(
                    parent_step=accepted.mechanical.step,
                    mode=mode.value,
                    pressure=step.state.pressure,
                )
            )
    try:
        triaxial_increment(
            accepted,
            material,
            ALPHA,
            STORAGE,
            -0.04,
            LATERAL,
            Drainage.UNDRAINED,
            max_iterations=1,
        )
    except RuntimeError:
        assert accepted.mechanical.fingerprint() == fingerprint
    else:
        raise AssertionError("Expected rejected increment")
    return dict(
        triaxial=rows,
        strength_trials=branches,
        component_checks="PASS",
        P15="UNDETERMINED",
        P16="UNDETERMINED",
    )


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(verify(), indent=2, allow_nan=False) + "\n")
