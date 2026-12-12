"""Rectangular flat shells, optional bonded translational patches on a 3D BEM solid.

Q4 membrane + Reissner-Mindlin bending with edge-midpoint tied shear.
Six global DOFs per node; a small penalty ties drilling to in-plane spin.
The formulation is linear elastic, with no shell offsets or geometric stiffness.
"""
import warnings
import numpy as np
from scipy.linalg import solve, LinAlgWarning
from scipy.sparse.linalg import gmres
from .model import BoundaryActions, build
from .precision import json_safe

_X = np.array([-1., 1., 1., -1.])
_Y = np.array([-1., -1., 1., 1.])


def _strain(a, b, xi, eta):
    N = (1+_X*xi)*(1+_Y*eta)/4
    dx = _X*(1+_Y*eta)/(2*a)
    dy = _Y*(1+_X*xi)/(2*b)
    # Engineering membrane strains and curvatures, then two transverse shears.
    B = np.zeros((9, 24))
    B[0, 0::6] = B[2, 1::6] = B[3, 4::6] = dx
    B[5, 3::6] = -dx
    B[1, 1::6] = B[2, 0::6] = B[5, 4::6] = dy
    B[4, 3::6] = -dy
    B[6, 2::6] = dx
    B[6, 4::6] = (1+_Y*eta)/4
    B[7, 2::6] = dy
    B[7, 3::6] = -(1+_X*xi)/4
    B[8, 5::6], B[8, 1::6], B[8, 0::6] = N, -dx/2, dy/2
    return B


def _facet(x, E, nu, thickness):
    a, b = np.linalg.norm(x[1]-x[0]), np.linalg.norm(x[3]-x[0])
    if (min(a, b, E, thickness) <= 0 or not -1 < nu < .5
            or not np.isfinite([E, nu, thickness]).all()):
        raise ValueError("Positive facet lengths, stiffness and thickness required")
    ex, ey = (x[1]-x[0])/a, (x[3]-x[0])/b
    if abs(ex @ ey) > 1e-9 or np.linalg.norm((x[2]-x[3])-(x[1]-x[0])) > 1e-9*max(a, b):
        raise ValueError("Use planar rectangles in perimeter order")
    axes = np.vstack([ex, ey, np.cross(ex, ey)])
    T = np.kron(np.eye(8), axes)
    Q = E/(1-nu**2)*np.array([[1., nu, 0.], [nu, 1., 0.], [0., 0., (1-nu)/2]])
    D = np.zeros((9, 9))
    D[:3, :3], D[3:6, 3:6] = thickness*Q, thickness**3*Q/12
    D[6, 6] = D[7, 7] = (5/6)*thickness*E/(2*(1+nu))
    D[8, 8] = 1e-5*thickness*E
    k = np.zeros((24, 24))
    for xi, eta in zip(_X/np.sqrt(3), _Y/np.sqrt(3)):
        B = _strain(a, b, xi, eta) @ T
        k += a*b/4*(B.T @ D @ B)
    return k, axes, a*b, (D @ _strain(a, b, 0., 0.) @ T)[:8]


def solid_patches(model, patches, nodes):
    """Uniform traction and area-averaged displacement form work-conjugate pairs."""
    if (model.get("dimension") != 3 or not patches or len(patches) > 64
            or any(r["material"].get("gamma", 0.) or "gamma_total" in r["material"]
                   for r in model["regions"])):
        raise ValueError("Specify 1..64 bonded patches on an unloaded 3D elastic solid")
    budget = sum(len(r["elements"])*(3 if r.get("element_order", model.get("element_order", 2)) == 0 else 18)
                 for r in model["regions"])
    if budget > 3000:
        raise ValueError("BEM patch verification budget exceeded")
    regions, pairs, paired = build(model)
    system = BoundaryActions(regions, pairs, paired)
    if any(np.any(x) for x in [*system.t0, *system.u0]):
        raise ValueError("Patch compliance requires a homogeneous BEM reference")
    masks, seen, ids = [], set(), []
    lookup = {r["name"]: k for k, r in enumerate(regions)}
    for patch in patches:
        node = patch["node"]
        if type(node) is not int or not 0 <= node < len(nodes) or node in ids:
            raise ValueError("Unique shell node per patch required")
        ids.append(node)
        k = lookup[patch["region"]]
        mesh = regions[k]["mesh"]
        w = np.zeros(len(mesh.x))
        area = 0.
        first = np.zeros(3)
        z, weights = mesh.regular_rule(8)
        for e in patch["elements"]:
            if type(e) is not int or not 0 <= e < mesh.ne or (k, e) in seen:
                raise ValueError("Specify distinct valid patch elements")
            seen.add((k, e))
            j = e*mesh.nfield
            points, jac, _ = mesh.geometry(e, z)
            mass = jac*weights
            w[j:j+mesh.nfield] = mass @ mesh.shape(z)
            first += mass @ (points-nodes[node])
            area += mass.sum()
        idx = np.flatnonzero(w)
        if (area <= 0 or np.linalg.norm(first/area) > 1e-8*mesh.scale
                or regions[k]["mask"][idx].any() or any((k, j) in paired for j in idx)):
            raise ValueError("External traction patch centroid must coincide with its shell node")
        masks.append((k, idx, w[idx]/area, area))
    C = np.zeros((3*len(ids), 3*len(ids)))
    op, pre = system.operator(), system.preconditioner()
    errors = []
    for j in range(len(C)):
        k, idx, _, area = masks[j//3]
        t = [np.zeros_like(v) for v in system.t0]
        t[k][idx, j % 3] = 1/area
        rhs = -system.apply(system.u0, t)
        x, flag = gmres(op, rhs, M=pre, rtol=1e-10, restart=100, maxiter=100)
        err = np.linalg.norm(op @ x-rhs)/max(np.linalg.norm(rhs), 1e-30)
        if flag or not np.isfinite(err) or err > 2e-10:
            raise ArithmeticError("3D BEM patch response not converged")
        errors.append(err)
        u = system.decode(x)[0]
        for i, (r, indices, w, _) in enumerate(masks):
            C[3*i:3*i+3, j] = w @ u[r][indices]
    if np.linalg.eigvalsh((C+C.T)/2).min() <= 0:
        raise ArithmeticError("Unstable BEM compliance")
    return C, ids, dict(bem_dof=system.n, max_unit_residual=max(errors),
                         reciprocity_defect=np.linalg.norm(C-C.T)/np.linalg.norm(C))


def solve_shell(nodes, facets, loads=None, supports=None, solid=None, patches=None):
    """Global xyz right-handed translations, then rotations. Pressure along local +z."""
    p = np.asarray(nodes, float)
    if (p.ndim != 2 or p.shape[1] != 3 or not 4 <= len(p) <= 500
            or not np.isfinite(p).all() or not facets):
        raise ValueError("4..500 finite xyz nodes and rectangular facets required")
    F = np.zeros(6*len(p))
    K = np.zeros((len(F), len(F)))
    parts = []

    def dofs(i):
        if type(i) is not int or not 0 <= i < len(p):
            raise ValueError("Unknown shell node")
        return np.arange(6*i, 6*i+6)

    for spec in facets:
        ids = spec["nodes"]
        if len(ids) != 4 or len(set(ids)) != 4:
            raise ValueError("Four different nodes per facet required")
        idx = np.concatenate([dofs(i) for i in ids])
        k, axes, area, recovery = _facet(p[ids], spec["E"], spec["nu"], spec["thickness"])
        K[np.ix_(idx, idx)] += k
        F[idx] += np.tile(np.r_[axes[2]*spec.get("pressure", 0.)*area/4, np.zeros(3)], 4)
        parts.append((idx, axes, recovery))
    for load in loads or []:
        values = np.asarray(load["values"], float)
        if values.shape != (6,):
            raise ValueError("Specify Fx, Fy, Fz, Mx, My, Mz")
        F[dofs(load["node"])] += values
    fixed = np.zeros(len(F), bool)
    for support in supports or []:
        idx = dofs(support["node"])
        for j in support["fixed"]:
            if type(j) is not int or not 0 <= j < 6:
                raise ValueError("Fixed DOF index must be 0..5")
            fixed[idx[j]] = True
    if not np.isfinite(F).all() or (solid is None) != (patches is None):
        raise ValueError("Check finite loads and paired solid / patches inputs")
    info = {}
    C, ids = np.empty((0, 0)), []
    if solid is not None:
        C, ids, info = solid_patches(solid, patches, p)
    G = np.zeros((len(C), len(F)))
    for i, node in enumerate(ids):
        G[3*i:3*i+3, dofs(node)[:3]] = np.eye(3)
    free = ~fixed
    A = np.block([[K[np.ix_(free, free)], G[:, free].T], [G[:, free], -C]])
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinAlgWarning)
        y = solve(A, np.r_[F[free], np.zeros(len(C))]) if len(A) else np.zeros(0)
    u = np.zeros_like(F)
    u[free] = y[:free.sum()]
    r = y[free.sum():]
    equilibrium = K @ u + G.T @ r-F
    residual = np.max(abs(equilibrium[free]), initial=0.)
    compatibility = np.max(abs(G @ u-C @ r), initial=0.)
    if residual > 1e-7*max(1., np.linalg.norm(F)) or compatibility > 1e-9:
        raise ArithmeticError("Shell equilibrium or bonded displacement checks failed")
    return json_safe(dict(displacements_m_rad=u.reshape(-1, 6),
                          support_reactions=np.where(fixed, equilibrium, 0.).reshape(-1, 6),
                          centre_resultants=[dict(local_axes=axes, N_M_Q=rec @ u[idx])
                                             for idx, axes, rec in parts],
                          forces_on_solid_kN=r.reshape(-1, 3), solid=info,
                          equilibrium_error=residual, compatibility_error_m=compatibility))
