"""Whole-space Green tensor for one backward-Euler Biot increment."""
from dataclasses import dataclass

import numpy as np
from scipy.special import k0, k1


@dataclass(frozen=True)
class BiotKernel:
    """Homogeneous isotropic plane strain (2D) or full space (3D).

    Inputs use the drained Lamé constants and hydraulic mobility D=k/gamma_w.
    Columns act on body force and fluid source rate. Rows return u and p.
    In 2D the Kelvin logarithm uses a unit reference length.
    """
    dimension: int
    shear: float
    lame: float
    alpha: float
    storage: float
    mobility: float
    dt: float

    def __post_init__(self):
        data = (self.shear, self.lame, self.alpha, self.storage, self.mobility, self.dt)
        if (self.dimension not in (2, 3) or not np.all(np.isfinite(data))
                or self.shear <= 0 or self.lame + 2*self.shear/3 <= 0
                or not 0 <= self.alpha <= 1 or self.storage < 0
                or self.mobility <= 0 or self.dt <= 0):
            raise ValueError("Invalid homogeneous Biot material or time step")

    @property
    def constrained_modulus(self):
        return self.lame + 2*self.shear

    def history_source(self, pressure, volume_strain):
        """Add this term to the physical source rate in the fluid equation."""
        return (self.storage*np.asarray(pressure)
                + self.alpha*np.asarray(volume_strain))/self.dt

    def evaluate(self, offset):
        """Return (G, dG/dx) at receiver minus source, excluding coincidence."""
        d = self.dimension
        x = np.asarray(offset, dtype=float)
        if x.shape != (d,) or not np.all(np.isfinite(x)):
            raise ValueError("Expected one finite receiver minus source vector")
        r = np.linalg.norm(x)
        if not 0 < r < np.inf:
            raise ValueError("The Biot kernel requires a finite nonzero separation")
        n = x/r
        identity = np.eye(d)
        nn = np.outer(n, n)
        tangent = identity - nn
        angular = (np.einsum("ik,j->ijk", tangent, n)
                   + np.einsum("i,jk->ijk", n, tangent))/r
        normal_gradient = np.einsum("ij,k->ijk", nn, n)
        H = self.constrained_modulus
        scale = 4*np.pi if d == 2 else 8*np.pi
        a = (1/self.shear + 1/H)/scale
        b = (1/self.shear - 1/H)/scale
        if d == 2:
            elastic = -a*np.log(r)*identity + b*nn
            elastic_gradient = -a/r*np.einsum("ij,k->ijk", identity, n) + b*angular
        else:
            elastic = (a*identity + b*nn)/r
            elastic_gradient = -np.einsum("ij,k->ijk", elastic/r, n) + b*angular/r

        c = (self.storage + self.alpha**2/H)/self.dt
        frequency = np.sqrt(c/self.mobility)
        z = frequency*r
        if d == 2:
            if c:
                Y = k0(z)/(2*np.pi*self.mobility)
                Y1 = -z*k1(z)/(2*np.pi*self.mobility*r)
                if z < .01:
                    log = np.log(z/2) + np.euler_gamma
                    F1 = r/(2*np.pi*self.mobility)*(
                        (log-.5)/2 + z*z*(log-1.25)/16)
                else:
                    F1 = (z*k1(z)-1)/(2*np.pi*c*r)
            else:
                Y = -np.log(r)/(2*np.pi*self.mobility)
                Y1 = -1/(2*np.pi*self.mobility*r)
        else:
            Y = np.exp(-z)/(4*np.pi*self.mobility*r)
            Y1 = -(1+z)*Y/r
            if c and z < .01:
                F1 = (-.5 + z/3 - z*z/8 + z**3/30 - z**4/144)/(4*np.pi*self.mobility)
            elif c:
                F1 = (np.expm1(-z) + z*np.exp(-z))/(4*np.pi*c*r*r)

        value = np.zeros((d+1, d+1))
        gradient = np.zeros((d+1, d+1, d))
        value[:d, :d], gradient[:d, :d] = elastic, elastic_gradient
        value[d, d], gradient[d, d] = Y, Y1*n
        if self.alpha:
            F2 = -Y - (d-1)*F1/r
            hessian = F1/r*tangent + F2*nn
            # The displacement correction contains another inverse Laplacian.
            # J = (B - D F)/c, where -Delta B is the Laplace Green function.
            if d == 2 and z < .01:
                j_radial = (-np.log(frequency/2)-np.euler_gamma
                            - z*z*(log-1.25)/8)/(4*np.pi*c)
                j_difference = -z*z*(2*log-1.5)/(32*np.pi*c)
            elif d == 3 and z < .01:
                j_radial = -(z/3-z*z/8+z**3/30-z**4/144)/(4*np.pi*c*r)
                j_difference = (z*z/8-z**3/15+z**4/48)/(4*np.pi*c*r)
            else:
                B1 = r*(np.log(r)-.5)/(4*np.pi) if d == 2 else -1/(8*np.pi)
                B2_minus_B1_r = 1/(4*np.pi) if d == 2 else 1/(8*np.pi*r)
                j_radial = (B1-self.mobility*F1)/(c*r)
                j_difference = (B2_minus_B1_r-self.mobility*(F2-F1/r))/c
            j3 = -F1 - (d-1)*j_difference/r
            third = (j_difference/r*np.einsum("ij,k->ijk", tangent, n)
                     + j3*normal_gradient + j_difference*angular)
            coupling = self.alpha/H
            coefficient = coupling**2/self.dt
            value[:d, :d] += coefficient*(j_radial*identity+j_difference*nn)
            gradient[:d, :d] += coefficient*third
            value[:d, d] = -coupling*F1*n
            value[d, :d] = value[:d, d]/self.dt
            gradient[:d, d] = -coupling*hessian
            gradient[d, :d] = gradient[:d, d]/self.dt
        return value, gradient

    def boundary(self, offset, normal):
        """Return (single, double) in the representation G(t,-j_n) - double(u,p).

        The flux argument is the pressure-driven outward Darcy flux. Supply
        j_n + k*grad(z)·n when the prescribed data include gravity.
        """
        d = self.dimension
        n = np.asarray(normal, dtype=float)
        if n.shape != (d,) or not np.isclose(np.linalg.norm(n), 1, rtol=0, atol=1e-10):
            raise ValueError("Expected an outward unit normal")
        single, gradient = self.evaluate(offset)
        source_gradient = -gradient
        du = source_gradient[:, :d, :]
        divergence = np.trace(du, axis1=1, axis2=2)
        double = np.empty_like(single)
        double[:, :d] = (self.shear*((du + du.transpose(0, 2, 1)) @ n)
                         + (self.lame*divergence + self.alpha/self.dt*single[:, d])[:, None]*n)
        double[:, d] = self.mobility*(source_gradient[:, d, :] @ n)
        return single, double


def biot_batch(kernel, offsets):
    """Batched 2D/3D P17 Green values and receiver derivatives for M2L and P2P."""
    d = kernel.dimension
    x = np.asarray(offsets, float)
    if x.shape[-1:] != (d,):
        raise ValueError("Kernel dimension and offsets must agree")
    shape = x.shape[:-1]
    x = x.reshape(-1, d)
    r = np.linalg.norm(x, axis=1)
    if not np.all(np.isfinite(r) & (r > 0)):
        raise ValueError("Finite noncoincident Biot offsets required")
    n = x / r[:, None]
    I = np.eye(d)
    nn = n[:, :, None] * n[:, None, :]
    T = I - nn
    angular = (np.einsum("nik,nj->nijk", T, n) + np.einsum("ni,njk->nijk", n, T)) / r[
        :, None, None, None
    ]
    H = kernel.constrained_modulus
    scale = 4 * np.pi if d == 2 else 8 * np.pi
    a = (1 / kernel.shear + 1 / H) / scale
    b = (1 / kernel.shear - 1 / H) / scale
    G = np.zeros((len(r), d + 1, d + 1))
    grad = np.zeros((len(r), d + 1, d + 1, d))
    if d == 2:
        G[:, :d, :d] = -a * np.log(r)[:, None, None] * I + b * nn
        grad[:, :d, :d, :] = (
            -a * np.einsum("ij,nk->nijk", I, n / r[:, None]) + b * angular
        )
    else:
        elastic = (a * I + b * nn) / r[:, None, None]
        G[:, :d, :d] = elastic
        grad[:, :d, :d, :] = (-np.einsum("nij,nk->nijk", elastic, n) + b * angular) / r[
            :, None, None, None
        ]
    c = (kernel.storage + kernel.alpha**2 / H) / kernel.dt
    D = kernel.mobility
    freq = np.sqrt(c / D)
    z = freq * r
    if d == 3:
        Y = np.exp(-z) / (4 * np.pi * D * r)
        Y1 = -(1 + z) * Y / r
    elif c:
        Y = k0(z) / (2 * np.pi * D)
        Y1 = -freq * k1(z) / (2 * np.pi * D)
    else:
        Y = -np.log(r) / (2 * np.pi * D)
        Y1 = -1 / (2 * np.pi * D * r)
    G[:, d, d] = Y
    grad[:, d, d] = Y1[:, None] * n
    if kernel.alpha:
        if d == 2:
            log = np.log(z / 2) + np.euler_gamma
            F1 = np.where(
                z < 0.01,
                r / (2 * np.pi * D) * ((log - 0.5) / 2 + z * z * (log - 1.25) / 16),
                (z * k1(z) - 1) / (2 * np.pi * c * r),
            )
            F2 = -Y - F1 / r
            jr = np.where(
                z < 0.01,
                (-np.log(freq / 2) - np.euler_gamma - z * z * (log - 1.25) / 8)
                / (4 * np.pi * c),
                (r * (np.log(r) - 0.5) / (4 * np.pi) - D * F1) / (c * r),
            )
            jd = np.where(
                z < 0.01,
                -z * z * (2 * log - 1.5) / (32 * np.pi * c),
                (1 / (4 * np.pi) - D * (F2 - F1 / r)) / c,
            )
        else:
            F1 = np.where(
                z < 0.01,
                (-0.5 + z / 3 - z * z / 8 + z**3 / 30 - z**4 / 144) / (4 * np.pi * D),
                (np.expm1(-z) + z * np.exp(-z)) / (4 * np.pi * c * r * r),
            )
            F2 = -Y - 2 * F1 / r
            jr = np.where(
                z < 0.01,
                -(z / 3 - z * z / 8 + z**3 / 30 - z**4 / 144) / (4 * np.pi * c * r),
                (-1 / (8 * np.pi) - D * F1) / (c * r),
            )
            jd = np.where(
                z < 0.01,
                (z * z / 8 - z**3 / 15 + z**4 / 48) / (4 * np.pi * c * r),
                (1 / (8 * np.pi * r) - D * (F2 - F1 / r)) / c,
            )
        coeff = kernel.alpha / H
        G[:, :d, :d] += (coeff**2 / kernel.dt) * (
            jr[:, None, None] * I + jd[:, None, None] * nn
        )
        third = (
            np.einsum("nij,nk->nijk", T, n * (jd / r)[:, None])
            + np.einsum("nij,nk->nijk", nn, n * (-F1 - (d - 1) * jd / r)[:, None])
            + jd[:, None, None, None] * angular
        )
        grad[:, :d, :d, :] += coeff**2 / kernel.dt * third
        G[:, :d, d] = -coeff * F1[:, None] * n
        G[:, d, :d] = G[:, :d, d] / kernel.dt
        grad[:, :d, d, :] = -coeff * (
            (F1 / r)[:, None, None] * T + F2[:, None, None] * nn
        )
        grad[:, d, :d, :] = grad[:, :d, d, :] / kernel.dt
    return G.reshape(*shape, d + 1, d + 1), grad.reshape(*shape, d + 1, d + 1, d)
