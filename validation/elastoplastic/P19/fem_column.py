"""Independent continuous-P1 Darcy discretization of the unit square."""

import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def solve(n, probes):
    coords = np.linspace(0.0, 1.0, n + 1)
    points = np.stack(np.meshgrid(coords, coords), axis=-1).reshape(-1, 2)
    grid = Delaunay(points)
    cells = grid.simplices
    # The first two rows of transform hold gradients of barycentric coordinates.
    two = grid.transform[:, :2, :]
    gradient = np.concatenate((two, -two.sum(axis=1, keepdims=True)), axis=1)
    area = 0.5 / abs(np.linalg.det(two))
    stiffness = 0.25 * area[:, None, None] * (gradient @ gradient.transpose(0, 2, 1))
    size = len(points)
    K = coo_matrix(
        (
            stiffness.ravel(),
            (np.repeat(cells, 3, axis=1).ravel(), np.tile(cells, (1, 3)).ravel()),
        ),
        shape=(size, size),
    ).tocsr()
    fixed = (points[:, 0] == 0.0) | (points[:, 0] == 1.0)
    h = np.zeros(size)
    h[fixed] = 1.0 + points[fixed, 0]
    h[~fixed] = spsolve(K[~fixed][:, ~fixed], -(K[~fixed] @ h))
    ix = grid.find_simplex(probes)
    if np.any(ix < 0):
        raise ValueError("Probes must lie inside FEM mesh")
    bary = np.einsum("nij,nj->ni", two[ix], probes - grid.transform[ix, 2, :])
    basis = np.column_stack((bary, 1.0 - bary.sum(axis=1)))
    field = np.einsum("ni,ni->n", basis, h[cells[ix]])
    flux = -0.25 * np.einsum("ni,nij->nj", h[cells[ix]], gradient[ix])
    imbalance = (K @ h)[fixed].sum()
    return field, flux, float(imbalance)
