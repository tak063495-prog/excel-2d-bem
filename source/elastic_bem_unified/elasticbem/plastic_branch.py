"""Bounded alternative seeds for a stalled cohesionless plane-strain solve.

The closed-form principal return here is a search surrogate. Every candidate
is re-evaluated with the full constitutive implementation, and only the
ordinary BEM trial can certify and commit a state.
"""
import warnings

import numpy as np
from scipy.linalg import LinAlgWarning, solve
from scipy.optimize import root

from .constitutive_mc import ConstitutiveError
from .elastoplastic import NonlinearError


def projected_stress(trial, sine):
    """Zero cohesion, zero dilation, composite tensile apex, xx yy zz xy.

    Shear flow preserves the trace. On the smooth face, the middle stress
    stays fixed and the extreme stresses satisfy s1 = k*s3. If this reverses
    ordering, the corresponding pair must coincide on an edge instead.
    """
    a, b, c, d = trial.T
    avg = (a+b)*.5
    radius = np.hypot((a-b)*.5, d)
    upper, lower = avg+radius, avg-radius
    hi, lo = np.maximum(c, upper), np.minimum(c, lower)
    total = a+b+c
    middle = total-hi-lo
    k = (1-sine)/(1+sine)
    least = (hi+lo)/(1+k)
    least = np.where(k*least < middle, total/(1+2*k),
                     np.where(least > middle, total/(2+k), least))
    plastic = hi > k*lo
    s1 = np.where(plastic, k*least, hi)
    s3 = np.where(plastic, least, lo)
    s2 = total-s1-s3
    zz = np.where(c >= upper, s1, np.where(c < lower, s3, s2))
    mean = (total-zz)*.5
    gap = np.where(c >= upper, s2, s1) - np.where(c < lower, s2, s3)
    ratio = np.divide(gap*.5, radius, out=np.zeros_like(radius), where=radius > 0)
    result = np.column_stack((mean+(a-b)*.5*ratio, mean-(a-b)*.5*ratio, zz, d*ratio))
    result[total > 0] = 0.
    return result


def branch_seed(problem, factor, parent, trace):
    """Probe both deviatoric subspaces after ordinary continuation fails."""
    materials = [mat for _, _, mat in problem.bindings]
    if (not 0 < len(materials) <= 32 or any(not m.composite_apex or
            m.tensile_strength is not None for m in materials)):
        return None
    trace.update(attempted=True, evaluations=0, candidates=[])
    origin = problem.plastic_vector(parent.plastic_states)
    g, q = problem.components(factor)
    eps = (g*problem.epsilon_elastic + q*problem.epsilon_surface + problem.S@origin).reshape(-1, 3)
    nu = np.array([m.nu for m in materials])
    sine = np.sin(np.deg2rad([m.phi_deg for m in materials]))
    trial = np.column_stack((eps[:, 0], eps[:, 1], np.zeros(len(eps)), eps[:, 2]))/(1+nu[:, None])
    trial[:, :3] += (nu/((1+nu)*(1-2*nu))*eps[:, :2].sum(axis=1))[:, None]
    trial = trial.ravel()-origin
    scale = np.max(abs(trial))
    if not np.isfinite(scale) or scale == 0:
        return None
    trial /= scale
    response = problem.elastic_correction

    def residual(x):
        trace["evaluations"] += 1
        t = trial + response@x
        return x-t+projected_stress(t.reshape(-1, 4), sine).ravel()

    # Linearized deviatoric responses supply directions, never material
    # parameters. Use a small spectral shift to separate near-null modes.
    identity = np.eye(problem.np)
    roots = []
    for normals in (2, 3):
        block = np.eye(4)
        if normals == 2:
            block[2, 2] = 0.
        block[:normals, :normals] -= 1./normals
        project = np.kron(np.eye(problem.m), block)
        for shift, rhs in ((.01, project@trial), (.01, trial), (.001, -residual(np.zeros_like(trial)))):
            try:
                with warnings.catch_warnings(), np.errstate(all="raise"):
                    warnings.simplefilter("error", LinAlgWarning)
                    direction = solve((1-shift)*identity-project@response, rhs)
                    candidate = root(residual, -.1*direction, method="hybr",
                                     options={"xtol": 1e-10, "maxfev": 800})
                x = candidate.x
                if (not np.isfinite(x).all() or np.max(abs(candidate.fun))*scale > problem.tolerance
                        or any(np.allclose(x, y, rtol=1e-6, atol=1e-7) for y, _ in roots)):
                    continue
                raw = problem.reduced_residual(origin+scale*x, factor, parent)[0]
            except (ConstitutiveError, NonlinearError, LinAlgWarning, np.linalg.LinAlgError,
                    FloatingPointError):
                continue
            if np.isfinite(raw).all() and np.max(abs(raw)) <= problem.tolerance:
                roots.append((x, raw))
    if not roots:
        return None
    roots.sort(key=lambda item: np.linalg.norm(item[0]))
    trace["candidates"] = [dict(increment_norm=float(scale*np.linalg.norm(x)),
                                 original_max=float(np.max(abs(raw)))) for x, raw in roots]
    trace["selection"] = "Smallest scaled plastic increment among located roots; uniqueness is not established."
    x, raw = roots[0]
    return origin+scale*x, raw
