"""Reproduce point, boundary, and initial-history checks for the Biot kernel."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from elasticbem.biot_kernel import BiotKernel
from elasticbem.material import Material, gradients, kernels


def sphere(d, order=20):
    angles = np.arange(2*order)*np.pi/order
    circle = np.column_stack((np.cos(angles), np.sin(angles)))
    if d == 2:
        return circle, np.full(len(circle), np.pi/order)
    z, wz = roots_legendre(order)
    return (np.vstack([np.column_stack((np.sqrt(1-a*a)*circle, np.full(len(circle), a)))
                      for a in z]), np.repeat(wz*np.pi/order, len(circle)))


def checks(d, storage, dt):
    kernel = BiotKernel(d, 2.1, 1.5, .78, storage, .17, dt)
    point = np.linspace(.17, .43, d)
    G, grad = kernel.evaluate(point)
    reverse = kernel.evaluate(-point)[0]
    W = np.diag([1]*d + [-dt])
    reciprocal = np.max(abs(W @ G - (W @ reverse).T))
    basis = np.eye(d)
    step = 1e-4

    def derivative(f, e):
        return (f(point-2*step*e)-8*f(point-step*e)
                + 8*f(point+step*e)-f(point+2*step*e))/(12*step)

    numeric_gradient = np.stack([derivative(lambda x: kernel.evaluate(x)[0], e)
                                 for e in basis], axis=-1)
    second = np.stack([derivative(lambda x: kernel.evaluate(x)[1], e)
                       for e in basis], axis=-1)
    laplacian = np.trace(second, axis1=2, axis2=3)
    div = np.einsum("iji->j", grad[:d])
    div_gradient = np.einsum("ijik->kj", second[:d])
    mechanics = (-kernel.shear*laplacian[:d]
                 - (kernel.lame+kernel.shear)*div_gradient
                 + kernel.alpha*grad[d].T)
    fluid = (-kernel.mobility*laplacian[d]
             + (kernel.storage*G[d] + kernel.alpha*div)/dt)

    normals, weights = sphere(d)
    r = .45
    affine = np.diag(np.linspace(.09, -.02, d))
    center_u = np.linspace(.13, .29, d)
    p = 1.7
    sigma = (2*kernel.shear*affine
             + (kernel.lame*np.trace(affine)-kernel.alpha*p)*basis)
    boundary = np.zeros(d+1)
    jump = np.zeros((d+1, d+1))
    tiny = 1e-6
    for n, weight in zip(normals, weights):
        Gs, double = kernel.boundary(-r*n, n)
        boundary += weight*r**(d-1)*(
            Gs @ np.r_[sigma @ n, 0.] - double @ np.r_[center_u + r*affine @ n, p])
        jump += weight*tiny**(d-1)*kernel.boundary(-tiny*n, n)[1]
    history = kernel.history_source(p, np.trace(affine))
    unit = basis[0]
    volume = weights.sum()*quad(
        lambda radius: kernel.evaluate(radius*unit)[0][-1, -1]*radius**(d-1),
        0, r, epsabs=1e-11)[0]
    boundary[-1] += history*volume
    return dict(reciprocity=float(reciprocal),
                gradient=float(np.max(abs(grad-numeric_gradient))),
                point_pde=float(max(np.max(abs(mechanics)), np.max(abs(fluid)))),
                point_normalization=float(np.max(abs(jump+np.eye(d+1)))),
                initial_history=float(np.max(abs(boundary-np.r_[center_u, p]))))


def uncoupled(d):
    material = Material(E=7., nu=.23, dimension=d)
    D, dt, S = .21, .4, 0.
    kernel = BiotKernel(d, material.mu, material.lam, 0., S, D, dt)
    x = np.linspace(.1, .9, d)
    n = np.eye(d)[-1]
    value, derivative = kernel.evaluate(x)
    ref, _ = kernels(x[None], np.zeros((1, d)), material)
    grad, _ = gradients(x, np.zeros((1, d)), n[None], material)
    radius = np.linalg.norm(x)
    pressure = -np.log(radius)/(2*np.pi*D) if d == 2 else 1/(4*np.pi*D*radius)
    return dict(uncoupled=float(max(np.max(abs(value[:d, :d]-ref[0, 0])),
                                    np.max(abs(derivative[:d, :d]-grad[0])),
                                    abs(value[d, d]-pressure), np.max(abs(value[:d, d])),
                                    np.max(abs(value[d, :d])))))


def smooth_volume(d):
    """Convolve compact manufactured loads with G and verify u and p at the origin."""
    material = BiotKernel(d, 2.5, 1.4, .7, .03, .18, .4)
    direction, p0 = np.linspace(.3, .5, d), 1.3
    normals, angular_weights = sphere(d, 5)
    radial_nodes, weights = roots_legendre(20)
    estimate = np.zeros(d+1)
    # Geometrically subdivide the innermost interval for the 2D logarithm.
    edges = np.r_[0., 2.**np.arange(-12, 1)]
    for lo, hi in zip(edges[:-1], edges[1:]):
        for t, weight in zip(radial_nodes, weights):
            r = (hi+lo+(hi-lo)*t)/2
            m = 1-r*r
            for n, omega in zip(normals, angular_weights):
                x = r*n
                grad = -8*m**3*x
                hess = -8*m**3*np.eye(d)+48*m*m*np.outer(x, x)
                laplacian = np.trace(hess)
                force = (-material.shear*laplacian*direction
                         - (material.lame+material.shear)*(hess @ direction)
                         + material.alpha*p0*grad)
                fluid = (material.alpha*(grad @ direction)/material.dt
                         + p0*(material.storage*m**4/material.dt-material.mobility*laplacian))
                measure = omega*weight*(hi-lo)/2*r**(d-1)
                estimate += measure*(material.evaluate(-x)[0] @ np.r_[force, fluid])
    exact = np.r_[direction, p0]
    return dict(smooth_volume=float(np.linalg.norm(estimate-exact)/np.linalg.norm(exact)))


def planar_jump(d):
    # Independently integrate the signed double layer over a flat unit patch.
    # At an interior smooth point its two traces differ by the identity.
    kernel = BiotKernel(d, 2., 1., .8, .04, .2, .3)
    n = np.eye(d)[-1]
    eps = 1e-6
    def pair(r):
        x = np.eye(d)[0]*r
        plus = kernel.boundary(x+eps*n, n)[1]
        minus = kernel.boundary(x-eps*n, n)[1]
        opposite_plus = kernel.boundary(-x+eps*n, n)[1]
        opposite_minus = kernel.boundary(-x-eps*n, n)[1]
        return (plus-minus+opposite_plus-opposite_minus)/2
    # Refine the radial quadrature around eps using a tangent substitution.
    end = np.arctan(1/eps)
    def integrate(i, j):
        def integrand(t):
            r = eps*np.tan(t)
            area = 2 if d == 2 else 2*np.pi*r
            return area*eps/np.cos(t)**2 * pair(r)[i, j]
        return quad(integrand, 0, end, epsabs=1e-9, limit=180)[0]
    diagonal = np.asarray([integrate(i, i) for i in range(d+1)])
    if d == 3:
        diagonal[:2] = diagonal[:2].mean()
    return float(np.max(abs(diagonal-1)))


def main(path):
    limits = dict(reciprocity=1e-12, gradient=1e-8, point_pde=1e-8,
                  point_normalization=1e-8, initial_history=1e-8, planar_jump=5e-6, uncoupled=1e-12, smooth_volume=1e-8)
    cases = {f"{d}D-S{storage}-dt{dt}": checks(d, storage, dt)
             for d in (2, 3) for storage in (0., .023) for dt in (.12, 4.)}
    cases["2D-plane"], cases["3D-plane"] = ({"planar_jump": planar_jump(d)} for d in (2, 3))
    cases.update({f"{d}D-uncoupled": uncoupled(d) for d in (2, 3)})
    cases.update({f"{d}D-smooth-volume": smooth_volume(d) for d in (2, 3)})
    failures = [f"{case}/{name}" for case, metrics in cases.items()
                for name, result in metrics.items() if not np.isfinite(result) or result > limits[name]]
    report = dict(kernel_checks="FAIL" if failures else "PASS", phase_gate="UNDETERMINED",
                  limits=limits, cases=cases, failures=failures)
    Path(path).write_text(json.dumps(report, indent=2)+"\n")
    print(report["kernel_checks"], failures)
    return bool(failures)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
