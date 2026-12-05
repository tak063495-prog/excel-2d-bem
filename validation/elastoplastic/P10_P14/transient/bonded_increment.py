"""Closed two-material column with an exact, uniform undrained pressure increment."""

import json
import sys
import numpy as np
from verify_hydro import (
    two_material_model,
    OneWayElasticity,
    PressureCell,
    support,
    SupportCell,
    insulated,
    wall,
    HydraulicRegion,
    HydraulicInterface,
    FixedStressBEM,
)


def run(nu, dt, k):
    model = two_material_model(2, "plane_strain")
    model.update(solver=dict(backend="dense"), gravity_direction=[-1.0, 0.0])
    alpha = np.array([0.7, 0.85])
    load = 20.0
    for i, item in enumerate(model["regions"]):
        item["material"].update(gamma=alpha[i] * 9.81, nu=nu if i else 0.25)
        item["boundary_conditions"] = []
        for panel, ids in enumerate(item["elements"]):
            face = np.array(item["vertices"])[ids]
            if np.allclose(face[:, 0], 1.0):
                continue
            kinds = (
                ["u", "u"]
                if np.allclose(face[:, 0], 0.0)
                else ["t", "t"] if np.allclose(face[:, 0], 2.0) else ["t", "u"]
            )
            bc = dict(elements=[panel], type=kinds, values=[0.0, 0.0])
            item["boundary_conditions"].append(bc)
            if np.allclose(face[:, 0], 2.0):
                loaded = bc
    baseline = OneWayElasticity(model)
    loaded["values"] = [-load, 0.0]
    mechanics = OneWayElasticity(model)
    regions, cells, pressure = [], [], []
    H = []
    for i, part in enumerate(mechanics.actions.regions):
        mesh, mat = part["mesh"], part["mat"]
        H.append(mat.lam + 2 * mat.mu)
        bc = insulated(mesh)
        for panel in wall(mesh, 1.0):
            del bc[panel]
        regions.append(HydraulicRegion(mesh, k * (i + 1), bc))
        cell = SupportCell(support(2).vertices + np.array([i, 0]))
        cells.append([cell])
        pressure.append(
            [PressureCell(cell, {(0, 0): 9.81 * (2 - cell.center[0]), (1, 0): -9.81})]
        )
    links = [
        HydraulicInterface(
            (0, wall(regions[0].mesh, 1.0)[0]), (1, wall(regions[1].mesh, 1.0)[0])
        )
    ]
    H = np.array(H)
    # Select material storage to yield a common exact undrained pressure rise.
    exact_pressure = 0.5 * load
    storage = alpha * (load / exact_pressure - alpha) / H
    exact_strain = (-load + alpha * exact_pressure) / H
    base = baseline.solve(pressure, alpha)
    prob = FixedStressBEM(
        mechanics, regions, links, cells, storage, alpha, vertical=[1.0, 0.0]
    )

    try:
        FixedStressBEM(
            mechanics, regions, links, cells, [0.0, 0.0], alpha, vertical=[1.0, 0.0]
        )
    except ValueError as exc:
        if "null-space" not in str(exc):
            raise
    else:
        raise AssertionError(
            "Unconstrained zero-storage component was silently accepted"
        )

    def initial_strain(i):
        mat = mechanics.actions.regions[i]["mat"]
        return (
            lambda x: np.trace(base.evaluate(i, x)[2], axis1=1, axis2=2)
            * (1 - 2 * mat.nu)
            / mat.E
        )

    initial = prob.state_from_fields(
        [lambda x: 9.81 * (2 - x[:, 0])] * 2, [initial_strain(i) for i in range(2)]
    )
    saved = (tuple(initial.pressure), tuple(initial.volume_strain))
    try:
        prob.advance(initial, [0.0, 0.0], dt, max_iterations=1)
    except RuntimeError as exc:
        if "rejected" not in str(exc):
            raise
    else:
        raise AssertionError("One trial iteration unexpectedly converged")
    if (initial.pressure, initial.volume_strain) != saved:
        raise AssertionError("Rejected increment mutated the accepted state")
    step = prob.advance(initial, [0.0, 0.0], dt)
    direct = prob.advance(initial, [0.0, 0.0], dt, monolithic=True)
    dp = np.array(step.state.pressure) - initial.pressure
    strain = np.array(step.state.volume_strain) - initial.volume_strain
    return dict(
        nu=nu,
        dt=dt,
        k=k,
        storage=storage.tolist(),
        oscillation_amplitude=np.ptp(dp) / exact_pressure,
        pressure_error=max(abs(dp / exact_pressure - 1)),
        strain_error=max(abs(strain / np.repeat(exact_strain, 3) - 1)),
        pressure_root_difference=np.linalg.norm(
            np.array(step.state.pressure) - direct.state.pressure
        )
        / np.linalg.norm(dp),
        mass=max(row["relative_error"] for row in step.mass_balance),
        interface_flux_defect=max(map(abs, step.interface_flux_defect)),
        residual=max(
            step.iterations[-1], step.fluid.residual, step.mechanics.boundary_residual
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(float, sys.argv[1:])), indent=2))
