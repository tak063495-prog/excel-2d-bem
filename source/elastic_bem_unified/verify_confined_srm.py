import json
import sys
from pathlib import Path
import numpy as np
from elasticbem.biot_material import (
    BiotPoint,
    Drainage,
    confined_column_increment,
    strength_trial,
    triaxial_increment,
)
from elasticbem.constitutive_mc import MCParameters, PlasticState
from elasticbem.srm_reference import infinite_slope_factor, refine_stability_bracket


def verify_column(steps):
    material = MCParameters(nu=0.15, c=5, phi_deg=30, psi_deg=5)
    alpha, storage, g = 0.8, 0.0001, 0.0004
    dt = 2.0 / steps
    strain0 = -50 * (1 - 2 * material.nu) / material.E
    initial = PlasticState(strain=strain0 * np.eye(3), stress=-50 * np.eye(3))
    state = BiotPoint(initial, 0.0)
    z, p, multiplier = strain0, 0.0, 0.0
    C = material.principal_C
    s = np.sin(np.deg2rad(material.psi_deg))
    flow = np.array([(1 + s) / 2, (1 + s) / 2, -(1 - s)])
    yield_normal = np.array([1.5, 0.0, -0.5])
    discharged = stress_error = pressure_error = strain_error = mass_error = 0.0
    snapshots = [state]
    for i in range(steps):
        load = -50 - 600 * min((i + 1) * dt, 1.0)

        # Independent linear system on the elastic or compressive MC branch.
        def equations(x, plastic):
            zn, pn, lam = x
            stress = C @ (np.array([strain0, strain0, zn]) - lam * flow)
            return np.array(
                [
                    stress[2] - alpha * pn - load,
                    alpha * (zn - z) + storage * (pn - p) + dt * g * pn,
                    (
                        yield_normal @ stress - material.intercept
                        if plastic
                        else lam - multiplier
                    ),
                ]
            )

        for plastic in (False, True):
            base = equations(np.zeros(3), plastic)
            x = np.linalg.solve(
                np.column_stack([equations(v, plastic) - base for v in np.eye(3)]),
                -base,
            )
            if plastic or equations(x, True)[2] <= 1e-10:
                break
        old = state
        state, outflow, _ = confined_column_increment(
            old, material, alpha, storage, load, 0.0, g, dt
        )
        if i + 1 in (steps // 2, steps):
            snapshots.append(state)
        z, p, multiplier = x
        discharged += outflow
        pressure_error = max(pressure_error, abs(state.pressure - p))
        strain_error = max(strain_error, abs(state.mechanical.strain[2, 2] - z))
        stress_error = max(stress_error, abs(state.total_stress(alpha)[2, 2] - load))
        parts = [
            alpha * (state.mechanical.strain[2, 2] - old.mechanical.strain[2, 2]),
            storage * (state.pressure - old.pressure),
            outflow,
        ]
        mass_error = max(mass_error, abs(sum(parts)) / max(1e-9, sum(map(abs, parts))))
    assert multiplier > 0 and discharged > 0
    assert (
        pressure_error < 1e-8
        and strain_error < 1e-10
        and stress_error < 1e-7
        and mass_error < 1e-7
    )
    branches = []
    for snapshot in snapshots:
        signature = snapshot.mechanical.fingerprint()
        for mode in Drainage:
            fork, reduced = strength_trial(snapshot, material, 1.05)
            lateral = snapshot.total_stress(alpha)[0, 0]
            kwargs = dict(equilibrium_pressure=0.0) if mode is Drainage.DRAINED else {}
            increment = triaxial_increment(
                fork,
                reduced,
                alpha,
                storage,
                snapshot.mechanical.strain[2, 2] - 0.0001,
                lateral,
                mode,
                **kwargs
            )
            if mode is Drainage.FROZEN:
                assert increment.state.pressure == snapshot.pressure
            elif mode is Drainage.DRAINED:
                assert increment.state.pressure == 0.0
            else:
                assert abs(increment.fluid_content_change) < 1e-12
            assert snapshot.mechanical.fingerprint() == signature
            branches.append(
                dict(
                    time=snapshot.mechanical.step * dt,
                    mode=mode.value,
                    accepted_pressure=snapshot.pressure,
                    trial_pressure=increment.state.pressure,
                )
            )
    return dict(
        steps=steps,
        strength_trials=branches,
        pressure_error_kPa=pressure_error,
        strain_error=strain_error,
        stress_error_kPa=stress_error,
        mass_relative=mass_error,
        final_pressure_kPa=float(p),
        settlement_per_unit_height=strain0 - z,
        cumulative_drainage=discharged,
    )


def verify_srm():
    results = []
    for pressure in (90.0, 30.0, 15.0, 0.0):
        exact = infinite_slope_factor(5.0, 30.0, 100.0, pressure, 25.0)

        def equilibrium(f):
            angle = np.arctan(np.tan(np.deg2rad(30.0)) / f)
            return bool(5.0 / f + (100.0 - pressure) * np.tan(angle) >= 25.0)

        lo, hi = refine_stability_bracket(equilibrium, 0.25, 4.0)
        assert lo <= exact <= hi and hi - lo <= 0.005
        results.append(dict(pressure_kPa=pressure, exact=exact, bracket=[lo, hi]))
    try:
        refine_stability_bracket(
            lambda f: True if f == 1 else False if f == 4 else None, 1.0, 4.0
        )
    except RuntimeError:
        pass
    else:
        raise AssertionError("Unresolved trial counted as collapse")
    return results


if __name__ == "__main__":
    report = dict(
        lumped_column=[verify_column(n) for n in (10, 20, 40)],
        prescribed_pressure_slope=verify_srm(),
    )
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
