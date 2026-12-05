"""Path following of the frictional DD surface under strength reduction.

Unknowns: the nodal tangential slip increment u (jump = previous + L u, L = length scale) and
lambda = 1/F (strength multiplier, c/F and tan(phi)/F). Interface tractions are affine in the
jump (ClosedInterface: shear = s0 + S j, compression = p0 + P j), so for a fixed stick/slip
set the equations are bilinear in (j, lambda). Each step is solved by a semi-smooth Newton
method on the same proximal Coulomb residual as ClosedInterface.solve,

    R_i = s_i/E - clip(s_i/E - u_i, -Lim_i, Lim_i),   Lim_i = lambda (c + tan(phi) <p_i - pw>)/E,

with its generalized (consistent) Jacobian including dR/dlambda, plus one control equation:

  * "displacement": mean signed slip  m(j) = sigma * mean(j)  prescribed (monotonic), F free;
  * "arclength": Crisfield cylindrical constraint  sqrt(mean(dj^2) + psi^2 dlambda^2) = ds,
    root chosen along the previous increment (handles limit points and snap-back in m).

Every accepted step is a converged ClosedInterface state (same convergence report fields
and 1e-8 thresholds as ClosedInterface.solve) and is incremental from the previous accepted
slip (path-dependent friction). The whole-surface limit is the peak / plateau of F along the
path; the caller records sliding nodes and force residuals per step.
"""
import numpy as np

from .contact import ContactResult


class PathFailure(RuntimeError):
    pass


def _parts(problem, law, pressure=0.):
    E, Ls = problem.stress_scale, problem.length_scale
    s0 = np.sum(problem.tangent * problem.base_traction, axis=1)
    p0 = -np.sum(problem.normal * problem.base_traction, axis=1)
    return E, Ls, s0, p0, problem.shear_response, problem.pressure_response, np.broadcast_to(
        np.asarray(pressure, float), (problem.count,))


def coulomb_residual(problem, law, previous, u, lam, pressure=0., jacobian=False):
    E, Ls, s0, p0, S, P, pw = _parts(problem, law, pressure)
    jump = previous + Ls * u
    s, p = s0 + S @ jump, p0 + P @ jump
    target = s / E - u
    strength = law.cohesion + law.friction * np.maximum(p - pw, 0)
    lim = lam * strength / E
    R = s / E - np.clip(target, -lim, lim)
    if not jacobian:
        return R
    n = problem.count
    sj = S * Ls / E
    lj = lam * law.friction * (p > pw)[:, None] * P * Ls / E
    up, dn = target > lim, target < -lim
    J = np.where(up[:, None], sj - lj, np.where(dn[:, None], sj + lj, np.eye(n)))
    dl = np.where(up, -strength / E, np.where(dn, strength / E, 0.))
    return R, J, dl, up | dn


def first_slip_lambda(problem, law, pressure=0.):
    """lambda = 1/F at the first slip of the bonded state (F_first = min strength/|shear|)."""
    E, Ls, s0, p0, S, P, pw = _parts(problem, law, pressure)
    strength = law.cohesion + law.friction * np.maximum(p0 - pw, 0)
    return float(1 / np.min(strength / np.maximum(np.abs(s0), 1e-300)))


def solve_step(problem, law, previous, lam_prev, control, *, guess=None, pressure=0., tol=1e-12,
               max_iter=100):
    """One controlled step from the accepted state (previous, lam_prev).

    control: ("displacement", sigma, m_target) or ("arclength", ds, psi, direction) where
    direction = (dj_prev, dlam_prev) of the previous increment (or None for the first step).
    """
    n, Ls = problem.count, problem.length_scale
    u, lam = (np.zeros(n), lam_prev) if guess is None else (np.array(guess[0], float), float(guess[1]))

    def full(u, lam):
        R, J, dl, slide = coulomb_residual(problem, law, previous, u, lam, pressure, True)
        if control[0] == "displacement":
            _, sigma, m = control
            g = (sigma * np.mean(previous + Ls * u) - m) / Ls
            gu, gl = np.full(n, sigma / n), 0.
        else:
            _, ds, psi, _ = control
            dj = Ls * u
            a = np.sqrt(np.mean(dj ** 2) + (psi * (lam - lam_prev)) ** 2)
            g = (a - ds) / Ls
            gu = (dj * Ls / n) / max(a, 1e-300) / Ls
            gl = psi ** 2 * (lam - lam_prev) / max(a, 1e-300) / Ls
        F = np.r_[R, g]
        Jf = np.zeros((n + 1, n + 1))
        Jf[:n, :n], Jf[:n, n], Jf[n, :n], Jf[n, n] = J, dl, gu, gl
        return F, Jf, slide

    F, Jf, slide = full(u, lam)
    norm = np.max(abs(F))
    for it in range(max_iter):
        if norm <= tol:
            return u, lam, it, slide
        try:
            d = np.linalg.solve(Jf, -F)
        except np.linalg.LinAlgError:
            d = np.linalg.lstsq(Jf, -F, rcond=None)[0]
        t = 1.
        while t > 1e-6:
            un, ln = u + t * d[:n], lam + t * d[n]
            if ln > 0:
                Fn, Jn, sn = full(un, ln)
                nn = np.max(abs(Fn))
                if nn < (1 - 1e-4 * t) * norm or nn <= tol:
                    break
            t *= .5
        else:
            if norm <= 1e-10:  # round-off floor; acceptance is re-checked by finish() at 1e-8
                return u, lam, it, slide
            raise PathFailure(f"line search failed at iteration {it}, residual {norm:.3e}")
        u, lam, F, Jf, slide, norm = un, ln, Fn, Jn, sn, nn
    if norm <= tol:
        return u, lam, max_iter, slide
    raise PathFailure(f"no convergence in {max_iter} iterations, residual {norm:.3e}")


def finish(problem, law, previous, u, lam, pressure=0., message="", iterations=0):
    """ContactResult for an accepted path state (same report fields as ClosedInterface.solve)."""
    Ls = problem.length_scale
    pw = np.broadcast_to(np.asarray(pressure, float), (problem.count,))
    jump = previous + u * Ls
    z = problem.bonded + problem.response @ jump
    uu, tt = problem.boundary.decode(z)
    uu = [value + offset for value, offset in zip(uu, problem.boundary.u0)]
    tt = [value + offset for value, offset in zip(tt, problem.boundary.t0)]
    for node, (a, i, b, j) in enumerate(problem.boundary.pairs):
        uu[a][i] += problem.tangent[node] * jump[node]
    interface_t = np.array([tt[a][i] for a, i, b, j in problem.boundary.pairs])
    displacement_jump = np.array([uu[a][i] - uu[b][j] for a, i, b, j in problem.boundary.pairs])
    shear = np.sum(interface_t * problem.tangent, axis=1)
    compression = -np.sum(interface_t * problem.normal, axis=1)
    reduced = law.reduced(1 / lam)
    capacity = reduced.strength(compression, pw)
    boundary_error = np.linalg.norm(problem.boundary.apply(uu, tt) - problem.rhs)
    boundary_scale = max(np.linalg.norm(problem.rhs), np.linalg.norm(problem.boundary.apply(
        problem.boundary.u0, problem.boundary.t0)), Ls * np.finfo(float).eps)
    values = dict(boundary_relative=float(boundary_error / boundary_scale),
                  constitutive_relative=float(np.max(abs(coulomb_residual(problem, law, previous, u, lam, pressure)))),
                  normal_jump_relative=float(np.max(abs(np.sum(displacement_jump * problem.normal, axis=1))) / Ls),
                  tension_relative=float(max(0, np.max(pw - compression)) / problem.stress_scale),
                  iterations=iterations, message=message)
    values["converged"] = all(values[key] <= 1e-8 for key in (
        "boundary_relative", "constitutive_relative", "normal_jump_relative", "tension_relative"))
    return ContactResult(uu, tt, jump, shear, compression, capacity, abs(u) > 1e-8, values)


def follow(problem, law, *, mode="displacement", start_F=None, dm0=None, m_max=None, max_steps=200,
           grow=1.5, plateau_tol=1e-5, plateau_steps=4, psi=None, m_min=None, pressure=0., callback=None):
    """Follow F along increasing slip from the bonded first-slip state.

    Returns a list of step dicts (F, lambda, mean/max slip, sliding count, ContactResult) and a
    status: PLATEAU (all nodes sliding, |dF/F| < plateau_tol over plateau_steps steps),
    PEAK (F decreased after a maximum for plateau_steps steps), SLIP_CAP, STEP_CAP or FAILED.
    """
    n, Ls = problem.count, problem.length_scale
    E, _, s0, *_ = _parts(problem, law, pressure)
    sigma = -np.sign(np.sum(s0)) or 1.  # shear on side A opposes the slip increment
    lam = first_slip_lambda(problem, law, pressure) if start_F is None else 1 / start_F
    prev = np.zeros(n)
    dm = dm0 or 1e-6 * Ls
    m_max = m_max or .5 * Ls
    psi = psi or 1e-3 * Ls
    m_min = 1e-4 * Ls if m_min is None else m_min  # plateau/peak only judged after this mean slip
    steps, status = [], "STEP_CAP"
    last_inc = (np.zeros(n), -1.)  # first arc-length step: lambda = 1/F decreasing (towards larger F)
    guess = None if mode == "displacement" else (np.zeros(n), lam - .5 * dm / psi)
    m = 0.
    while len(steps) < max_steps:
        try:
            if mode == "displacement":
                control = ("displacement", sigma, m + dm)
            else:
                control = ("arclength", dm, psi, last_inc)
            u, lam_new, its, slide = solve_step(problem, law, prev, lam, control, guess=guess, pressure=pressure)
            if mode == "arclength":
                # keep the forward root: increment aligned with the previous one
                dot = np.mean(Ls * u * last_inc[0]) + psi ** 2 * (lam_new - lam) * last_inc[1]
                if dot < 0:
                    raise PathFailure("backward arc-length root")
        except PathFailure as error:
            dm *= .25
            guess = None if mode == "displacement" else (np.zeros(n), lam + .5 * dm / psi * np.sign(last_inc[1] or 1))
            if dm < 1e-12 * Ls:
                status = f"FAILED: {error}"
                break
            continue
        result = finish(problem, law, prev, u, lam_new, pressure, "semi-smooth Newton", its)
        if not result.report["converged"]:
            dm *= .25
            guess = None
            if dm < 1e-12 * Ls:
                status = "FAILED: accepted Newton state did not pass the contact report"
                break
            continue
        inc = (Ls * u, lam_new - lam)
        prev, lam, last_inc = result.jump.copy(), lam_new, inc
        m = float(sigma * np.mean(prev))
        rec = dict(F=1 / lam, lam=lam, mean_slip_m=m, max_slip_m=float(np.max(abs(prev))),
                   sliding_nodes=int(np.count_nonzero(slide)), nodes=n, newton_iterations=its,
                   step_control=dm, result=result)
        steps.append(rec)
        if callback:
            callback(rec)
        # step size and predictor (secant)
        dm = dm * (grow if its <= 6 else 1.)
        guess = (inc[0] / Ls * (dm / max(np.sqrt(np.mean(inc[0] ** 2)), 1e-300)) if mode == "arclength"
                 else inc[0] / Ls * (dm / max(abs(sigma * np.mean(inc[0])), 1e-300)), lam + inc[1])
        Fs = [s["F"] for s in steps]
        if len(Fs) > plateau_steps and m >= m_min:
            recent = np.array(Fs[-plateau_steps - 1:])
            if rec["sliding_nodes"] == n and np.max(abs(np.diff(recent))) / recent[-1] < plateau_tol:
                status = "PLATEAU"
                break
            peak = int(np.argmax(Fs))
            if peak < len(Fs) - plateau_steps and Fs[-1] < Fs[peak] * (1 - plateau_tol):
                status = "PEAK"
                break
        if m >= m_max:
            status = "SLIP_CAP"
            break
    return steps, status
