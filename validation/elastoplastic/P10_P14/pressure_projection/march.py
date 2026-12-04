"""Coarse drained BEM diagnostic, expected to reject the mass imbalance."""
from copy import deepcopy

import numpy as np

from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.seepage import HydraulicRegion
from generate_examples import region
from verify_hydro import constant, insulated, support, wall


def main():
    spec, faces = region("column", 2, n=32)
    spec["boundary_conditions"] = [
        dict(elements=faces[0], type=["u", "u"], values=[0., 0.]),
        dict(elements=faces[1], type=["t", "t"], values=[-20., 0.]),
        dict(elements=faces[2] + faces[3], type=["t", "u"], values=[0., 0.]),
    ]
    model = dict(dimension=2, regions=[spec], solver=dict(backend="dense"),
                 integration=dict(boundary_order=24, self_order=64))
    mechanics = OneWayElasticity(deepcopy(model))
    material = mechanics.actions.regions[0]["mat"]
    mesh = mechanics.actions.regions[0]["mesh"]
    conductivity, storage, alpha, dt = .02, .001, .7, .1
    conditions = insulated(mesh)
    for panel in wall(mesh, 1.):
        conditions[panel] = ("pressure", 0.)
    problem = FixedStressBEM(
        mechanics, [HydraulicRegion(mesh, conductivity, conditions)],
        (), [[support(2)]], [storage], [alpha], vertical=[1., 0.])

    def pressure(points):
        x = points[:, 0]
        return 9.81 * (1 - x) + np.cos(np.pi * x / 2)

    def strain(points):
        return (-20 + alpha * pressure(points)) / (material.lam + 2 * material.mu)

    state = problem.state_from_fields([pressure], [strain])
    for i in range(3):
        answer = problem.advance(state, [constant(0.)], dt)
        state = answer.state
        import json
        print(json.dumps(dict(step=i+1, mass=answer.global_relative_mass_error,
                   pressure=state.pressure, outflow=answer.mass_balance[0]["outflow"])),flush=True)


if __name__ == "__main__":
    main()
