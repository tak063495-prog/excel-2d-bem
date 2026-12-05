"""Closed traction-controlled column compared with the P15 independent axial solve."""

import numpy as np
from verify_hydro import region, support, insulated, constant
from elasticbem.constitutive_mc import MCParameters, PlasticState
from elasticbem.biot_material import (
    BiotPoint,
    confined_column_increment,
    Drainage,
    strength_trial,
)
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.seepage import HydraulicRegion
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.hydroplastic import HydroplasticBEM, HydroplasticState


def confined(observations=None, *, hydraulic_backend="dense"):
    alpha, storage, dt = 0.7, 0.003, 0.2
    mat = MCParameters(E=10000.0, nu=0.15, c=2.0, phi_deg=25.0, psi_deg=5.0)
    parent = None
    reference = BiotPoint(PlasticState(), 0.0)
    history = []
    for load in (-10.0, -25.0, -18.0):
        spec, faces = region("confined", 2, E=mat.E, nu=mat.nu)
        spec["material"]["gamma"] = alpha * 9.81
        spec["boundary_conditions"] = [
            dict(elements=faces[0], type=["u", "t"], values=[0.0, 0.0]),
            dict(elements=faces[1], type=["t", "t"], values=[load, 0.0]),
            dict(elements=faces[2] + faces[3], type=["t", "u"], values=[0.0, 0.0]),
        ]
        mechanics = OneWayElasticity(
            dict(
                dimension=2,
                regions=[spec],
                solver=dict(backend="dense"),
                gravity_direction=[-1.0, 0.0],
            )
        )
        mesh = mechanics.actions.regions[0]["mesh"]
        model = FixedStressBEM(
            mechanics,
            [HydraulicRegion(mesh, 0.02, insulated(mesh))],
            (),
            [[support(2)]],
            [storage],
            [alpha],
            vertical=[1.0, 0.0],
            hydraulic_backend=hydraulic_backend,
        )
        hydro = lambda x: 9.81 * (1 - x[:, 0])
        baseline = model.state_from_fields([hydro], [constant(0.0)])
        if parent is None:
            parent = HydroplasticState(baseline, ((PlasticState(),),))
        solver = HydroplasticBEM(model, [mat])
        step = solver.advance(parent, [0.0], dt)
        reference, _, _ = confined_column_increment(
            reference, mat, alpha, storage, load, 0.0, 0.0, dt
        )
        pressure = np.asarray(step.state.hydro.pressure) - baseline.pressure
        top = np.concatenate(
            [np.arange(j * mesh.nfield, (j + 1) * mesh.nfield) for j in faces[1]]
        )
        settlement = -step.coupled.mechanics.displacement[0][top, 0].mean()
        if observations is not None:
            observations.append(
                dict(
                    load_kPa=load,
                    pressure_kPa=list(step.state.hydro.pressure),
                    settlement_m=float(settlement),
                    plastic_history=step.state.points[0][0].to_dict(),
                )
            )
        residual = dict(
            pressure=float(max(abs(pressure - reference.pressure))),
            settlement=float(abs(settlement + reference.mechanical.strain[2, 2])),
            equivalent_plastic_strain=float(
                abs(
                    step.state.points[0][0].equivalent_plastic_strain
                    - reference.mechanical.equivalent_plastic_strain
                )
            ),
        )
        assert max(residual.values()) < 1e-6, residual
        if load == -25.0:
            modes = {}
            for mode in Drainage:
                options = {"gauge_head": 1.0} if mode is Drainage.DRAINED else {}
                trial = solver.strength_increment(step.state, 1.2, mode, **options)
                old, reduced = strength_trial(reference, mat, 1.2)
                if mode is Drainage.UNDRAINED:
                    expected, _, _ = confined_column_increment(
                        old, reduced, alpha, storage, load, 0.0, 0.0, dt
                    )
                    excess = expected.pressure
                else:
                    excess = reference.pressure if mode is Drainage.FROZEN else 0.0
                    expected, _, _ = confined_column_increment(
                        old, reduced, 0.0, storage, load + alpha * excess, 0.0, 0.0, dt
                    )
                if mode is Drainage.FROZEN:
                    settlement_limit = -expected.mechanical.strain[2, 2]
                observed = np.asarray(trial.state.hydro.pressure) - baseline.pressure
                err_p = float(max(abs(observed - excess)))
                err_u = float(
                    abs(
                        trial.coupled.mechanics.displacement[0][top, 0].mean()
                        - expected.mechanical.strain[2, 2]
                    )
                )
                assert max(err_p, err_u) < 1e-6, (mode, err_p, err_u)
                modes[mode.value] = dict(
                    excess_pressure_kPa=excess,
                    pressure_error=err_p,
                    displacement_error=err_u,
                )
            assert (
                abs(
                    modes[Drainage.FROZEN.value]["excess_pressure_kPa"]
                    - modes[Drainage.UNDRAINED.value]["excess_pressure_kPa"]
                )
                > 1e-4
            )

            def within_settlement_limit(factor, trial):
                travel = trial.coupled.mechanics.displacement[0][top, 0].mean()
                return bool(-travel <= settlement_limit)

            bracket = solver.strength_bracket(
                step.state, Drainage.FROZEN, 1.06, 1.31, within_settlement_limit
            )
            assert (
                bracket[0] <= 1.2 <= bracket[1] and bracket[1] - bracket[0] <= 0.005
            ), bracket
            residual["settlement_limit_bracket"] = bracket
            residual["strength_modes"] = modes
        history.append(residual)
        parent = step.state
    assert reference.mechanical.equivalent_plastic_strain > 0
    return history
