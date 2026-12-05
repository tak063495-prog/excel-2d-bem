"""Reproduce cross-branch spatial-history and kernel tests."""

import json
from pathlib import Path
import sys
import numpy as np
from elasticbem.constitutive_mc import MCParameters, PlasticState, integrate
from elasticbem.hydroplastic import HydroplasticBEM, HydroplasticState
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.seepage import HydraulicRegion
from verify_hydro import region, insulated, support, constant
from elasticbem import Mesh


def spatial():
    alpha, S = 0.7, 0.003
    material = MCParameters(E=10000.0, nu=0.15, c=2.0, phi_deg=25.0, psi_deg=5.0)
    spec, _ = region("specimen", 2, E=material.E, nu=material.nu)
    mesh = Mesh(spec["vertices"], spec["elements"], 2, 2)
    spec["material"]["gamma"] = alpha * 9.81
    target = np.diag([-0.006, 0.0])
    spec["boundary_conditions"] = [
        dict(
            elements=[i],
            type=["u", "u"],
            values=(
                mesh.x[i * mesh.nfield : (i + 1) * mesh.nfield] @ target.T
            ).tolist(),
        )
        for i in range(mesh.ne)
    ]
    mech = OneWayElasticity(
        dict(dimension=2, regions=[spec], solver=dict(backend="dense"))
    )
    mesh = mech.actions.regions[0]["mesh"]
    model = FixedStressBEM(
        mech,
        [HydraulicRegion(mesh, 0.02, insulated(mesh))],
        (),
        [[support(2)]],
        [S],
        [alpha],
    )
    initial = model.state_from_fields(
        [lambda x: 9.81 * (1 - x[:, -1])], [constant(0.0)]
    )
    old = HydroplasticState(initial, ((PlasticState(),),))
    solver = HydroplasticBEM(model, [material])
    signature = old.points[0][0].fingerprint()
    try:
        solver.advance(old, [0.0], 0.2, max_evaluations=1)
    except RuntimeError as exc:
        assert "budget exhausted" in str(exc)
    else:
        raise AssertionError("Expected rejection of incomplete plastic iteration")
    assert old.points[0][0].fingerprint() == signature
    reduced = solver.advance(old, [0.0], 0.2)
    full = solver.advance(old, [0.0], 0.2, reduced=False)
    exact = integrate(target, material, state="plane_strain").state
    point = reduced.state.points[0][0]
    assert point.equivalent_plastic_strain > 0
    metrics = dict(
        pressure=float(
            np.max(
                abs(
                    np.array(reduced.state.hydro.pressure)
                    - initial.pressure
                    + alpha * np.trace(target) / S
                )
            )
        ),
        plastic=float(np.linalg.norm(point.plastic_strain - exact.plastic_strain)),
        stress=float(
            np.linalg.norm(point.stress - exact.stress) / np.linalg.norm(exact.stress)
        ),
        root=float(
            np.linalg.norm(point.stress - full.state.points[0][0].stress)
            / np.linalg.norm(point.stress)
        ),
        mass=reduced.coupled.global_relative_mass_error,
    )
    assert max(metrics.values()) < 1e-7, metrics
    from elasticbem.biot_domain import BiotDomainStep

    P = material.elastic.stress(point.plastic_strain)
    direct = BiotDomainStep(model, old.hydro, [0.0], 0.2, eigenstress=[P], order=14)
    center = model.cells[0][0].cell.center[None]
    observed = direct.evaluate(center)[0]
    split = reduced.coupled.mechanics.evaluate(0, center)
    metrics["kernel_displacement"] = float(np.linalg.norm(observed[:2] - split[0][0]))
    metrics["kernel_pressure"] = float(abs(observed[-1] - split[3][0]))
    metrics["kernel_boundary_residual"] = float(direct.residual)
    assert (
        metrics["kernel_pressure"] < 1e-4 and metrics["kernel_displacement"] < 1e-6
    ), metrics
    carried = direct.hydro_state()
    metrics["history_pressure"] = float(
        np.max(abs(np.asarray(carried.pressure) - reduced.state.hydro.pressure))
    )
    metrics["history_strain"] = float(
        np.max(abs(np.asarray(carried.volume_strain) - np.trace(target)))
    )
    assert (
        metrics["history_pressure"] < 1e-4 and metrics["history_strain"] < 1e-6
    ), metrics
    held = BiotDomainStep(model, carried, [0.0], 0.2, eigenstress=[P], order=14)
    metrics["hold_pressure"] = float(abs(held.evaluate(center)[0, 2] - observed[2]))
    assert metrics["hold_pressure"] < 1e-4, metrics
    signature = point.fingerprint()
    from elasticbem.biot_material import Drainage

    for mode in Drainage:
        kwargs = {"gauge_head": 1.0} if mode is Drainage.DRAINED else {}
        trial = solver.strength_increment(reduced.state, 1.1, mode, **kwargs)
        assert point.fingerprint() == signature and trial.state.points[0][0].step == 2
        if mode is Drainage.FROZEN:
            assert trial.state.hydro.pressure == reduced.state.hydro.pressure
        if mode is Drainage.DRAINED:
            np.testing.assert_allclose(
                trial.state.hydro.pressure, initial.pressure, atol=1e-8
            )
        if mode is Drainage.UNDRAINED:
            assert trial.coupled.local_mass_error < 1e-8
        metrics[mode.value + "_stress_residual"] = trial.stress_residual
    return metrics


if __name__ == "__main__":
    from confined import confined
    from drainage import drainage_step

    results = dict(
        spatial=spatial(),
        confined=confined(),
        terzaghi=drainage_step(False),
        mandel=drainage_step(True),
    )
    for case, plate in (("terzaghi", False), ("mandel", True)):
        fine = drainage_step(plate, panels=4)
        assert fine["relative_pressure"] < results[case]["relative_pressure"]
        if plate:
            assert fine["relative_settlement"] < results[case]["relative_settlement"]
        results[case]["refined"] = fine
    Path(sys.argv[1]).write_text(json.dumps(results, indent=2) + "\n")
