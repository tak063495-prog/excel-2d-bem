"""2D Euler-Bernoulli frame with unilateral normal and Coulomb contacts.

Positive global directions are right and down, with clockwise rotation.
Forces are per unit out-of-plane width. Ground reactions in the result act
on the ground. This is a virgin monotone static contact calculation.
"""
import math
import numpy as np
from scipy.linalg import solve
from .precision import json_safe


def _number(v, name):
    if isinstance(v, bool) or not isinstance(v, (float, int)) or not math.isfinite(v):
        raise ValueError(f"Expected finite {name}")
    return float(v)


def _node(i, n):
    if type(i) is not int or not 0 <= i < n:
        raise ValueError("Invalid frame node index")
    return i


def _element(points, e):
    """Consistent nodal loads for linearly varying actions in global axes."""
    a, b = (_node(e[k], len(points)) for k in ("a", "b"))
    EA, EI = [_number(e[k], k) for k in ("EA", "EI")]
    vector = points[b]-points[a]
    L = np.linalg.norm(vector)
    if L <= 0 or min(EA, EI) <= 0:
        raise ValueError("Positive element length, EA and EI required")
    c, s = vector/L
    R = np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]])
    T = np.kron(np.eye(2), R)
    k = np.zeros((6, 6))
    k[np.ix_([0, 3], [0, 3])] = EA/L*np.array([[1, -1], [-1, 1]])
    j = [1, 2, 4, 5]
    k[np.ix_(j, j)] = EI/L**3*np.array([
        [12, 6*L, -12, 6*L], [6*L, 4*L**2, -6*L, 2*L**2],
        [-12, -6*L, 12, -6*L], [6*L, 2*L**2, -6*L, 4*L**2]])
    q = np.asarray(e.get("distributed", [0., 0.]), float)
    if q.shape != (2,) or not np.isfinite(q).all():
        raise ValueError("Two finite global distributed load components required")
    end = np.asarray(e.get("distributed_end", q), float)
    if end.shape != (2,) or not np.isfinite(end).all():
        raise ValueError("Two finite final load components required")
    x0, y0 = R[:2, :2] @ q
    x1, y1 = R[:2, :2] @ end
    f = L*np.array([(2*x0+x1)/6, (7*y0+3*y1)/20, L*(3*y0+2*y1)/60,
                    (x0+2*x1)/6, (3*y0+7*y1)/20, -L*(2*y0+3*y1)/60])
    return np.r_[3*a:3*a+3, 3*b:3*b+3], T, k, f


def _assemble(nodes, elements, loads, constraints):
    p = np.asarray(nodes, float)
    if (p.ndim != 2 or p.shape[1] != 2 or not 2 <= len(p) <= 500
            or not np.isfinite(p).all() or not elements):
        raise ValueError("2..500 finite frame nodes and at least one element required")
    n = len(p)
    K = np.zeros((3*n, 3*n))
    F = np.zeros(3*n)
    parts = [_element(p, e) for e in elements]
    for idx, T, k, f in parts:
        K[np.ix_(idx, idx)] += T.T @ k @ T
        F[idx] += T.T @ f
    for force in loads:
        i = _node(force["node"], n)
        F[3*i:3*i+3] += [_number(force.get(k, 0.), k) for k in ("Fx", "Fy", "M")]
    prescribed = {}
    for fix in constraints:
        i = _node(fix["node"], n)
        for j, k in enumerate(("ux", "uy", "rotation")):
            if k in fix:
                if 3*i+j in prescribed:
                    raise ValueError("Duplicate support constraint")
                prescribed[3*i+j] = _number(fix[k], k)
    return p, K, F, parts, prescribed


def _interface(p, contacts, soil):
    n = len(contacts)
    A = np.zeros((2*n, 3*len(p)))
    C = np.zeros((2*n, 2*n))
    gap, mu = np.zeros(n), np.zeros(n)
    stations = []
    for i, spec in enumerate(contacts):
        j = _node(spec["node"], len(p))
        direction = np.asarray(spec.get("normal", [0., 1.]), float)
        if direction.shape != (2,) or not np.isfinite(direction).all() or np.linalg.norm(direction) == 0:
            raise ValueError("Specify a nonzero normal into the soil")
        x, y = direction/np.linalg.norm(direction)
        A[2*i:2*i+2, 3*j:3*j+2] = [[x, y], [y, -x]]
        gap[i] = _number(spec.get("gap", 0.), "gap")
        mu[i] = _number(spec.get("mu", 0.), "mu")
        if min(mu[i], gap[i]) < 0:
            raise ValueError("Nonnegative friction and initial clearance required")
        for j2, key in enumerate(("kn", "kt")):
            if key in spec:
                stiffness = _number(spec[key], key)
                if stiffness <= 0:
                    raise ValueError("Provide a positive nodal spring stiffness")
                C[2*i+j2, 2*i+j2] = 1/stiffness
            elif soil is None and (j2 == 0 or mu[i]):
                raise ValueError("Provide stiffness for each active direction")
        if soil is not None:
            if abs(x) > 1e-12 or y < 0 or abs(p[j, 1]) > 1e-10:
                raise ValueError("Layered BEM contacts require a horizontal surface at y=0")
            stations.append(p[j, 0])
    diagnostics = {}
    if soil is not None:
        from .ground_stages import surface_flexibility
        compliance, diagnostics = surface_flexibility(stations, **soil)
        C += compliance
    return A, C, gap, mu, diagnostics

def solve_frame(nodes, elements, loads=None, constraints=None, contacts=None, soil=None, maxiter=100):
    """Active set with re-closure, slip direction and independent residual checks."""
    import warnings
    from scipy.linalg import LinAlgWarning
    contacts = contacts or []
    if not isinstance(maxiter, int) or not 1 <= maxiter <= 1000 or len(contacts) > 500:
        raise ValueError("Invalid iteration or contact budget")
    p, K, F, parts, prescribed = _assemble(nodes, elements, loads or [], constraints or [])
    A, C, gap, mu, diagnostics = _interface(p, contacts, soil)
    n, m = len(F), len(contacts)
    free = np.ones(n, bool)
    free[list(prescribed)] = False
    u = np.zeros(n)
    for i, v in prescribed.items():
        u[i] = v
    f = F[free]-K[free] @ u
    # Modes are 0 open, 1 sticking, 2 sliding right, -2 sliding left.
    modes = np.ones(m, int)
    seen = set()
    force_tol = 1e-8*max(np.linalg.norm(F, np.inf), 1.)
    for iteration in range(1, maxiter+1):
        key = tuple(modes)
        if key in seen:
            raise ArithmeticError("Contact active set cycled; no equilibrium certified")
        seen.add(key)
        B, D = A.copy(), -C.copy()
        g = np.zeros(2*m)
        g[::2] = gap
        for i, mode in enumerate(modes):
            j = 2*i
            if not mode:
                B[j:j+2] = 0.
                D[j:j+2] = 0.
                D[j:j+2, j:j+2] = np.eye(2)
                g[j] = 0.
            elif abs(mode) == 2 or mu[i] == 0:
                B[j+1] = 0.
                D[j+1] = 0.
                D[j+1, j:j+2] = [-np.sign(mode)*mu[i], 1.]
        L = np.block([[K[np.ix_(free, free)], A[:, free].T], [B[:, free], D]])
        rhs = np.r_[f, g-B[:, ~free] @ u[~free]]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", LinAlgWarning)
                y = solve(L, rhs) if len(rhs) else np.zeros(0)
        except (np.linalg.LinAlgError, LinAlgWarning) as error:
            raise ArithmeticError("Unrestrained or ill-conditioned contact system") from error
        u[free] = y[:free.sum()]
        r = y[free.sum():]
        relative = A @ u-C @ r
        opening = gap-relative[::2]
        slip = relative[1::2]
        normal, shear = r[::2], r[1::2]
        length_tol = 1e-9*max(1., np.linalg.norm(u, np.inf))
        new = modes.copy()
        for i, mode in enumerate(modes):
            if mode and normal[i] < -force_tol:
                new[i] = 0
            elif not mode and opening[i] < -length_tol:
                new[i] = 1
            elif mode == 1 and mu[i] and abs(shear[i]) > mu[i]*max(0., normal[i])+force_tol:
                new[i] = 2*np.sign(shear[i])
            elif abs(mode) == 2 and np.sign(mode)*slip[i] < -length_tol:
                new[i] = 1
        if np.array_equal(modes, new):
            break
        modes = new
    else:
        raise ArithmeticError("Contact iteration budget exceeded")

    residual = K @ u + A.T @ r - F
    imbalance = np.max(np.abs(residual[free]), initial=0.)
    if (imbalance > force_tol or np.any(normal < -force_tol) or np.any(opening < -length_tol)
            or np.any(np.abs(shear)-mu*np.maximum(normal, 0) > force_tol)
            or np.any((modes != 0) & (np.abs(opening) > length_tol))
            or np.any((modes == 0) & (np.abs(normal) > force_tol))
            or np.any((modes == 1) & (mu > 0) & (np.abs(slip) > length_tol))):
        raise ArithmeticError("Contact equilibrium or compatibility check failed")
    labels = {0: "open", 1: "stick", 2: "slip+", -2: "slip-"}
    states = []
    for i, spec in enumerate(contacts):
        name = "frictionless" if modes[i] and not mu[i] else labels[modes[i]]
        state = dict(node=spec["node"], mode=name, opening_m=opening[i], slip_m=slip[i],
                     normal_kN=normal[i], tangent_kN=shear[i])
        if soil is not None:
            state["pressure_kPa"] = normal[i]/diagnostics["strip_widths_m"][i]
        states.append(state)
    # End actions are the forces applied by the nodes to each isolated member.
    member = [(k @ (T @ u[idx])-f).reshape(2, 3) for idx, T, k, f in parts]
    return json_safe(dict(displacements_m_rad=u.reshape(-1, 3),
                          support_reactions_kN_kNm=np.where(free, 0., residual).reshape(-1, 3),
                          member_end_actions_NVM=member, contacts=states, iterations=iteration,
                          max_equilibrium_error=imbalance, soil=diagnostics))
