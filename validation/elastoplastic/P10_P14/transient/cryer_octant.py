"""First-step diagnostic on the coarsest inscribed octant of a pressurized sphere."""

import numpy as np
from elasticbem import Mesh
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.plastic_support import SupportCell
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.seepage import HydraulicRegion
from verify_hydro import constant


def main():
    E, nu, alpha, storage, gamma = 10.0, 0.25, 0.85, 0.008, 9.81
    bulk = E / (3 * (1 - 2 * nu))
    import sys

    level = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    vertices = [np.zeros(3), *np.eye(3)]
    surface = [(1, 2, 3)]
    for _ in range(level):
        mids = {}
        refined = []
        for a, b, c in surface:
            subt = []
            for i, j in ((a, b), (b, c), (c, a)):
                edge = tuple(sorted((i, j)))
                if edge not in mids:
                    middle = vertices[i] + vertices[j]
                    mids[edge] = len(vertices)
                    vertices.append(middle / np.linalg.norm(middle))
                subt.append(mids[edge])
            ab, bc, ca = subt
            refined.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
        surface = refined
    partition = [
        SupportCell(np.array([vertices[j] for j in (0, *tri)])) for tri in surface
    ]
    boundary = list(surface)
    for tri in surface:
        for i, j in zip(tri, np.roll(tri, -1)):
            if np.any((vertices[i] == 0) & (vertices[j] == 0)):
                boundary.append((0, int(j), i))
    elements, midsides = [], {}
    for face in boundary:
        ids = list(map(int, face))
        for i, j in zip(face, np.roll(face, -1)):
            edge = tuple(sorted((int(i), int(j))))
            if edge not in midsides:
                midsides[edge] = len(vertices)
                vertices.append((vertices[i] + vertices[j]) / 2)
            ids.append(midsides[edge])
        elements.append(ids)
    vertices = np.asarray(vertices).tolist()
    mesh = Mesh(vertices, elements, 3, 2)
    fluid, solid = {}, []
    for e, face in enumerate(mesh.curves):
        coord_plane = np.flatnonzero(np.all(face == 0, axis=0))
        kinds = ["t"] * 3
        points = mesh.x[e * mesh.nfield : (e + 1) * mesh.nfield]
        if len(coord_plane):
            kinds[coord_plane[0]] = "u"
            values = [0.0] * 3
            fluid[e] = ("flux", 0.0)
        else:
            normals = mesh.normal[e * mesh.nfield : (e + 1) * mesh.nfield]
            values = ((-1 + alpha * gamma * points[:, 2])[:, None] * normals).tolist()
            fluid[e] = ("head", 0.0)
        solid.append(dict(elements=[e], type=kinds, values=values))
    model = dict(
        dimension=3,
        gravity_direction=[0.0, 0.0, -1.0],
        solver=dict(backend="dense"),
        regions=[
            dict(
                name="octant",
                vertices=vertices,
                elements=elements,
                element_order=2,
                material=dict(E=E, nu=nu, gamma=alpha * gamma),
                boundary_conditions=solid,
            )
        ],
    )
    problem = FixedStressBEM(
        OneWayElasticity(model),
        [HydraulicRegion(mesh, 0.05 * gamma, fluid)],
        (),
        [partition],
        [storage],
        [alpha],
    )
    initial = alpha / (bulk * storage + alpha**2)
    state = problem.state_from_fields(
        [lambda x: initial - gamma * x[:, 2]], [constant((-1 + alpha * initial) / bulk)]
    )
    step = problem.advance(state, [0.0], 0.03, monolithic=True)
    print(step.mass_balance)


if __name__ == "__main__":
    main()
