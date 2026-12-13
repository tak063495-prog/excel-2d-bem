"""Boundary-only Kelvin potentials for a quadratic stress on a 2D triangle.

The six Bernstein functions are ordered 00, 11, 22, 01, 12, 20.
Integrals are evaluated in the local tangent coordinate s measured from the
target projection. The gradient moments integrate s**j * grad_x U, not the
derivative of the moving polynomial basis. See plastic_integrals for the
independent adaptive surface rule including the logarithm correction.
"""
import numpy as np

from .analytic_sources2d import line_potential
from .plastic_support import PolynomialStress


PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))


def basis(bary):
    return np.stack([bary[..., i]*bary[..., j]*(1 if i == j else 2)
                     for i, j in PAIRS], axis=-1)


def _gradients(cell):
    if cell.vertices.shape != (3, 2):
        raise ValueError("Quadratic sources require a triangle")
    return np.linalg.inv(np.column_stack((cell.vertices-cell.center, np.ones(3))))[:2].T


def polynomial(cell, coefficients):
    """Convert Bernstein tensors to the monomials used by the independent rule."""
    g = _gradients(cell)
    c = np.asarray(coefficients, float)
    if c.shape != (6, 3, 3) or not np.isfinite(c).all():
        raise ValueError("Six finite 3x3 stress coefficients required")
    result = {}
    for tensor, (i, j) in zip(c, PAIRS):
        a, b = g[i], g[j]
        factors = {(0, 0): 1/9, (1, 0): (a[0]+b[0])/3, (0, 1): (a[1]+b[1])/3,
                   (2, 0): a[0]*b[0], (0, 2): a[1]*b[1], (1, 1): a[0]*b[1]+a[1]*b[0]}
        for degree, value in factors.items():
            result[degree] = result.get(degree, 0.) + tensor*(value if i == j else 2*value)
    return PolynomialStress(cell.center, result)


def _moments(x, a, b, mat):
    length = np.linalg.norm(b-a)
    t = (b-a)/length
    n = np.array([t[1], -t[0]])
    lo, h = (a-x)@t, (a-x)@n
    hi = lo+length
    r0, r1 = np.maximum(lo**2+h*h, 1e-100), np.maximum(hi**2+h*h, 1e-100)
    l0 = .5*np.log(r0)-np.log(mat.log_reference)
    l1 = .5*np.log(r1)-np.log(mat.log_reference)
    delta = l1-l0
    theta = np.arctan2(hi, abs(h))-np.arctan2(lo, abs(h))
    angle = abs(h)*theta
    d_angle = np.sign(h)*theta + h*(lo/r0-hi/r1)
    tt = np.outer(t, t)
    diff = np.outer(n, n)-tt
    cross = np.outer(t, n)+np.outer(n, t)
    identity = np.eye(2)
    factor = 1/(8*np.pi*mat.mu*(1-mat.effective_nu))
    kappa = 3-4*mat.effective_nu

    def v(z):
        return z[:, None, None]

    def endpoint(s, r, log):
        return factor*(-kappa*v(log)*identity+tt+v(h*h/r)*diff+v(s*h/r)*cross)

    first = .5*(hi**2-lo**2)
    second = (hi**3-lo**3)/3
    # Integrate log(r) by parts. Rational moments follow from
    # s**2 / r**2 = 1 - h**2 / r**2.
    u, du, _, _ = line_potential(x, a, b, mat)
    moments, derivatives = [u], [du]
    data = (
        (first, .5*(r1*(l1-.5)-r0*(l0-.5)), h*delta, h*h*delta, h*(length-angle),
         2*h*delta+h**3*(1/r1-1/r0), length-angle-h*d_angle),
        (second, (hi**3*l1-lo**3*l0-second+h*h*(length-angle))/3,
         h*(length-angle), h*h*(length-angle), h*(first-h*h*delta),
         2*h*(length-angle)-h*h*d_angle, first-3*h*h*delta-h**4*(1/r1-1/r0)),
    )
    for power, (m, log, dlog, normal, mix, dn, dm) in enumerate(data, 1):
        tangent = power*moments[-1]-v(hi**power)*endpoint(hi, r1, l1)+v(lo**power)*endpoint(lo, r0, l0)
        derivative = -factor*(-kappa*v(dlog)*identity+v(dn)*diff+v(dm)*cross)
        moments.append(factor*(-kappa*v(log)*identity+v(m)*tt+v(normal)*diff+v(mix)*cross))
        derivatives.append(tangent[..., None]*t+derivative[..., None]*n)
    return np.stack(moments, axis=1), np.stack(derivatives, axis=1), t, n, h


def potentials(points, cell, mat, tensors, *, displacement_only=False):
    """Return displacement and stress maps, columns grouped by shape then tensor."""
    x = np.asarray(points, float)-cell.center
    directions = np.asarray(tensors, float)
    if (mat.dimension != 2 or mat.state != "plane_strain" or x.ndim != 2 or x.shape[1] != 2
            or directions.ndim != 3 or directions.shape[1:] != (3, 3)
            or not np.isfinite(x).all() or not np.isfinite(directions).all()
            or np.any(directions != directions.transpose(0, 2, 1)) or np.any(directions[:, :2, 2])):
        raise ValueError("Finite 2D plane strain sources without antiplane shear required")
    vertices = cell.vertices-cell.center
    g = _gradients(cell)
    bary = 1/3+x@g.T
    u = np.zeros((len(x), 6, len(directions), 2))
    grad = np.zeros(u.shape+(2,))
    coef = (3-4*mat.effective_nu)/(8*np.pi*mat.mu*(1-mat.effective_nu))
    d = directions[:, :2, :2]
    for a, b in zip(vertices, np.roll(vertices, -1, axis=0)):
        U, D, t, n, h = _moments(x, a, b, mat)
        if not displacement_only:
            offset = np.clip((x-a)@t, 0., np.linalg.norm(b-a))
            if np.any(np.linalg.norm(x-a-offset[:, None]*t, axis=1) <= 1e-10*cell.scale):
                raise ValueError("A stress on a support edge requires a side limit")
        tractions = d@n
        base = bary+h[:, None]*(g@n)
        slope = g@t
        for k, (i, j) in enumerate(PAIRS):
            weight = 1 if i == j else 2
            phi = weight*np.column_stack((base[:, i]*base[:, j],
                  base[:, i]*slope[j]+base[:, j]*slope[i], np.full(len(x), slope[i]*slope[j])))
            # div(P) = q0 + qn*h + qt*s on this edge.
            hessian = weight*(np.outer(g[i], g[j])+np.outer(g[j], g[i]))
            gradient = weight*(bary[:, i, None]*g[j]+bary[:, j, None]*g[i])
            q0 = np.einsum("dij,pj->pdi", d, gradient)
            qn, qt = d@(hessian@n), d@(hessian@t)
            hv = h[:, None, None]
            force = phi[:, :, None, None]*tractions
            force[:, 0] -= hv*(q0/2+hv*qn/3)
            force[:, 1] -= hv*qt/3
            correction = np.linalg.norm(b-a)*(q0/4+hv*qn/9)+((a+b-2*x)@t)[:, None, None]*np.linalg.norm(b-a)*qt/18
            u[:, k] += np.einsum("psij,psdj->pdi", U, force)-coef*hv*correction
            if not displacement_only:
                force[:, 0] -= hv*(q0/2+hv*qn/6)
                force[:, 1] -= hv*qt/6
                grad[:, k] += np.einsum("psijl,psdj->pdil", D, force)
    displacement = u.reshape(len(x), -1, 2).transpose(0, 2, 1)
    if displacement_only:
        return displacement
    strain = .5*(grad+grad.swapaxes(-1, -2))
    stress = mat.stress(strain.reshape(-1, 2, 2)).reshape(*u.shape[:-1], 3, 3)
    inside = np.min(bary, axis=1) > 0.
    stress[inside] -= basis(bary[inside])[:, :, None, None, None]*directions
    return displacement, stress.reshape(len(x), -1, 3, 3).transpose(0, 2, 3, 1)
