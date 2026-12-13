"""Local free term and conservative P2 projection for a dry MC gravity trial.

Only the principal-value and boundary integrals use Bernstein coefficients.
The singular local term uses the evolving plastic strain at each point.
Do not use this diagnostic to infer mesh convergence or a safety factor.
"""
from dataclasses import dataclass

import numpy as np

from .constitutive_mc import integrate
from .elastoplastic import _elastic_strain
from .quadratic_ground import QuadraticGround, _components, _tensor, fitting_sites, lattice
from .quadratic_triangle import basis


def free_terms(nu):
    """Coefficients of -P after the Kelvin integral over a shrinking disk.

    P = C:eps_pl. The disk contributes (1-beta) times the in-plane mean
    and (1-alpha) times the in-plane deviator. Both include plane strain.
    """
    return (1-2*nu)/(2*(1-nu)), 1/(4*(1-nu))


def area_rule():
    """Positive cell-average rule, exact on the six P2 Bernstein functions."""
    points = fitting_sites()
    # The symmetric grid covers the interior. The closely spaced rim
    # samples represent a thinner strip. Enforce the exact radial moment.
    w = np.ones(len(points))
    w[1+len(lattice(8)):] = .12
    w /= w.sum()
    r = ((points-1/3)**2).sum(axis=1)
    w *= 1+(1/6-w@r)*(r-w@r)/(w@(r-w@r)**2)
    if w.min() <= 0 or np.max(abs(w@basis(points)-1/6)) > 1e-13:
        raise ValueError("Invalid triangular area rule")
    return points, w


@dataclass(frozen=True)
class Parent:
    coefficients: np.ndarray
    # Local committed C:eps_pl in [in-plane mean, deviator, shear] order.
    eigen: np.ndarray


def local_update(raw, projected, old, sine, nu, B=None, X=None):
    """Solve sigma + L P_local = sigma_h + L P_h together with MC flow.

    The projected source has zero mean. Pressure in raw is positive in
    compression. A tensile trial activates the composite apex. At zero
    dilation and sin(phi)>1-2nu, zz lies inside the in-plane yield face.
    Return the stress correction in tension-positive components and,
    when requested, its derivative with respect to the P2 coefficients.
    """
    beta, alpha = free_terms(nu)
    pressure = raw[:, 0]+beta*old[:, 0]
    delta = alpha*(projected-old[:, 1:])
    trial = raw[:, 1:]+delta
    radius = np.linalg.norm(trial, axis=1)
    safe = np.where(radius > 0., radius, 1.)
    direction = trial/safe[:, None]
    ratio = sine*np.maximum(pressure, 0.)/safe
    ratio[(radius == 0.) & (pressure > 0.)] = 1.
    dev = delta-trial*np.maximum(1-ratio, 0.)[:, None]
    change = np.column_stack((raw[:, 0]-np.maximum(pressure, 0.), dev))
    if B is None:
        return change
    jac = np.zeros_like(B)
    jac[:, 0] = (pressure < 0.)[:, None]*B[:, 0]
    dt = B[:, 1:]+alpha*X
    dr = np.einsum("ij,ijk->ik", direction, dt)
    dp = (pressure > 0.)[:, None]*B[:, 0]
    jac[:, 1:] = alpha*X-np.where(
        (ratio < 1.)[:, None, None],
        (1-ratio)[:, None, None]*dt+direction[:, :, None]*
        (ratio[:, None]*dr-sine*dp)[:, None], 0.)
    return change, jac


class IntegralGround(QuadraticGround):
    """Couple each local update to the P2 integral by cell-average equality."""

    def extra_yield_sites(self):
        """Interior probes near joints of adjacent free boundary panels."""
        r = self.regions[0]
        mesh = r["mesh"]
        free = ~r["mask"].reshape(-1, 3, 2).any(axis=(1, 2))
        ends = mesh.elements[:, [0, -1]]
        starts = {int(a): i for i, (a, _) in enumerate(ends)}
        points = []
        for i, (a, b) in enumerate(ends):
            j = starts[int(b)]
            if not free[i] or not free[j]:
                continue
            v = mesh.vertices[b]
            u = mesh.vertices[ends[j, 1]]-mesh.vertices[a]
            tangent = u/np.linalg.norm(u)
            normal = np.array([-tangent[1], tangent[0]])
            h = min(mesh.element_length[i], mesh.element_length[j])
            for depth in (.01, .03, .08, .18):
                for shift in (0., -1., 1.):
                    point = v+h*depth*(normal+shift*tangent)
                    d = point-self.vertices[:, 0]
                    J = (self.vertices[:, 1:]-self.vertices[:, :1]).transpose(0, 2, 1)
                    a1, a2 = np.linalg.solve(J, d[..., None])[:, :, 0].T
                    if np.count_nonzero(np.minimum(np.minimum(a1, a2), 1-a1-a2) > 1e-8) == 1:
                        points.append(point)
        return np.array(points).reshape(-1, 2)

    def assemble_quadratic(self):
        super().assemble_quadratic()
        self.weights = area_rule()[1]

    def solve_coefficients(self, sine, parent):
        return self._solve(sine, parent, parent.coefficients.copy())

    def evaluate(self, x, sine, parent, weight):
        B, X = self.stress_map, self.eigen_map
        raw = self.elastic+B@x
        n = self.m*len(self.weights)
        change, jac = local_update(raw[:n], X[:n]@x, parent.eigen, sine, self.mat.nu, B[:n], X[:n])
        p, dev = raw[:, 0], raw[:, 1:]
        q = np.linalg.norm(dev, axis=1)
        scale = 2+4*self.mat.nu**2
        norm = np.sqrt(scale*p*p+2*q*q)
        dot = np.einsum("ij,ijk->ik", dev, B[:, 1:])
        dn = (scale*p[:, None]*B[:, 0]+2*dot)/np.maximum(norm, 1.)[:, None]
        # Keep a separate yield restriction on the *uncorrected* P2 field.
        limit = .013 if weight else .012
        excess = q-sine*p-limit*np.maximum(norm, 1.)
        dy = dot/np.maximum(q, 1e-14)[:, None]-sine*B[:, 0]-limit*dn*(norm > 1.)[:, None]
        c = self.centres[:n]
        active = (excess > 0.) & ~self.centres
        # The mean correction is zero iff the average projected source
        # matches the average committed local source (L is invertible).
        mean = self.weights@change.reshape(self.m, len(self.weights), 3)
        dmean = self.weights@jac.reshape(self.m, len(self.weights), -1)
        values = [2*change[c].ravel(), excess[active], 3*mean.ravel(), np.minimum(p, 0.)]
        blocks = [2*jac[c].reshape(-1, len(x)), dy[active], 3*dmean.reshape(-1, len(x)),
                  (p < 0.)[:, None]*B[:, 0]]
        if weight:
            penalty = 5000*self.mat.E
            values += [weight*change.ravel(), weight*.02*(x-parent.coefficients),
                       weight*penalty*(self.gap+self.gap_map@x)]
            blocks += [weight*jac.reshape(-1, len(x)), weight*.02*np.eye(len(x)),
                       weight*penalty*self.gap_map]
        return np.concatenate(values), np.vstack(blocks)

    def replay(self, raw, projected, parameters, history, loads):
        """Check the implicit solution by independent, 3D spectral MC returns.

        The first fixed-strength gravity path is proportional. Its full-load
        solution scales, but each material step still uses its actual parent.
        Subsequent strength reductions always start from the last local state.
        """
        old = committed(history, parameters)
        sine = np.sin(np.radians(parameters.phi_deg))
        beta, alpha = free_terms(self.mat.nu)
        change = local_update(raw, projected, old, sine, self.mat.nu)
        sign = np.array([-1., 1., 1.])
        L = np.array([beta, alpha, alpha])
        source = np.column_stack((np.zeros(len(raw)), projected))
        eigen = source-change/L
        corrected = _tensor(raw+sign*change, self.mat.nu)
        predicted = _tensor(sign*eigen, self.mat.nu)
        strain = _elastic_strain(corrected+predicted, self.mat)

        def size(a):
            return np.linalg.norm(a, axis=(1, 2))

        peak = np.zeros(len(raw))
        equation = np.zeros(len(raw))
        state = np.zeros(len(raw))
        for factor in loads:
            gravity, _ = self.components(factor)
            history = tuple(integrate(gravity*e[:2, :2], parameters, parent, state="plane_strain",
                                      need_tangent=False).state
                            for e, parent in zip(strain, history, strict=True))
            actual = np.array([h.stress for h in history])
            plastic = parameters.elastic.stress(np.array([h.plastic_strain for h in history]))
            scale = np.maximum(1., gravity*size(corrected))
            difference = size(actual-gravity*corrected)
            peak = np.maximum(peak, difference/scale)
            state = np.maximum(state, size(plastic-gravity*predicted)/np.maximum(1., gravity*size(predicted)))
            # Rebuild the integral equation with the returned state, not the
            # closed-form plastic predictor used to compute the trial strain.
            delta = L*(gravity*source-sign*_components(plastic))
            balance = actual-_tensor(gravity*raw+sign*delta, self.mat.nu)
            equation = np.maximum(equation, size(balance)/scale)
        correction = size(corrected-_tensor(raw, self.mat.nu))
        report = dict(samples=len(raw), material_updates=len(raw)*len(loads),
                      maximum_normalized_flow_difference=float(peak.max()),
                      maximum_normalized_integral_residual=float(equation.max()),
                      maximum_normalized_eigenstress_error=float(state.max()),
                      maximum_flow_stress_difference_kPa=float(difference.max()),
                      maximum_projection_correction_kPa=float(correction.max()),
                      mean_projection_correction_kPa=float(correction.mean()))
        if (not np.isfinite(list(report.values())).all()
                or max(peak.max(), state.max(), equation.max()) > 1e-8):
            raise ValueError("Local integral equation or independent MC history failed")
        detail = np.column_stack((corrected[:, 0, 0], corrected[:, 1, 1], corrected[:, 2, 2],
                                  corrected[:, 0, 1], correction, difference, peak, equation, state))
        return report, history, detail

    def check_integral(self, field, parameters, maps, table, histories, loads):
        """Recheck cell means and disjoint probes using separate histories."""
        x = field.coefficients
        n = self.m*len(self.weights)
        projected = self.eigen_map[:n]@x
        raw = self.elastic[:n]+self.stress_map[:n]@x
        fit, fitted, _ = self.replay(raw, projected, parameters, histories[0], loads)
        error = committed(fitted, parameters)-np.column_stack((np.zeros(n), projected))
        means = self.weights@error.reshape(self.m, -1, 3)
        fit["maximum_cell_average_error_kPa"] = float(np.max(abs(means)))
        if not np.isfinite(means).all() or np.max(abs(means)) > 1e-8:
            raise ValueError("Conservative local projection failed")
        _, owners, bary = maps[:3]
        projected = np.einsum("pi,pij->pj", basis(bary), x.reshape(self.m, 6, 2)[owners])
        sxx, syy, shear = table[:, [3, 4, 6]].T
        raw = np.column_stack((-.5*(sxx+syy), .5*(sxx-syy), shear))
        probes, audited, detail = self.replay(raw, projected, parameters, histories[1], loads)
        return dict(fitting=fit, probes=probes), (fitted, audited), detail


def committed(history, parameters):
    """Initial stress of each actual parent, including tensile-apex history."""
    ep = np.array([np.zeros((3, 3)) if h is None else h.plastic_strain for h in history])
    return _components(parameters.elastic.stress(ep))*[-1., 1., 1.]
