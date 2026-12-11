"""Frictional DD surface with tension cut-off (opening) and path following.

Extends ClosedInterface (zero normal jump everywhere) by a nodal normal gap g >= 0 with the
contact complementarity  g >= 0, p >= 0, g p = 0  written as  min(g/L, p/E) = 0  (semi-smooth).
Open nodes carry no traction (Coulomb limit set to 0, so shear = 0); closed nodes follow the
Coulomb law of ClosedInterface. The normal-jump response is built exactly like the tangential
one (H-matrix column times the node normal on side A). The physical separation
is -(u_A-u_B).n_A; its orientation cannot be chosen from a matrix diagonal.

Path following: unknowns (slip increment, gap increment, lambda = 1/F) with a semi-smooth Newton
method on the full generalized Jacobian, displacement control (prescribed mean signed slip) or
Crisfield arc-length control. Acceptance report fields extend ClosedInterface.solve with the same
1e-8 thresholds: boundary_relative, constitutive_relative (Coulomb + complementarity),
normal_jump_relative on CLOSED nodes, penetration_relative (negative gap), tension_relative on
closed nodes, open_traction_relative (traction on open nodes).
"""
import collections

import numpy as np
from scipy.linalg import lu_solve

from .contact import ContactResult
from .path import PathFailure


class OpeningInterface:
    def __init__(self, closed):
        if any(np.linalg.norm(closed.boundary.t0[a][i])>1e-9 for a,i,b,j in closed.pairs):
            raise ValueError('Opening on a pressurized cut is not qualified; dry cuts may cross a layered wet model.')
        self.c = closed
        action = closed.boundary
        n = closed.count
        if getattr(closed, "backend", "dense") != "dense":
            resp = closed.jump_response(closed.normal)  # opt-in fmm_contact backends
        else:
            rhs = np.zeros((action.n, n))
            for col, (a, i, b, j) in enumerate(closed.pairs):
                op = closed.regions[a]["op"]
                start, end = action.offsets[a:a + 2]
                rhs[start:end, col] = op.Hmatrix[:, 2 * i:2 * i + 2] @ closed.normal[col]
            resp = lu_solve(closed.factor, -rhs)
        groups = closed.interface_groups
        columns = np.array([c for _, _, c, _ in groups])
        scales = np.array([s for _, _, _, s in groups])
        rows = columns[:, None] + [2, 3]
        infl = resp[rows] * scales[:, None, None]
        sn = np.einsum("ni,nik->nk", closed.tangent, infl)
        pn = -np.einsum("ni,nik->nk", closed.normal, infl)
        # n_A points from A into B. Moving A along +n_A closes the gap.
        # With prescribed relative displacement, compression is a reaction:
        # separating initially bonded bodies releases their tensile reaction.
        self.orient = -1.
        self.normal_response = resp * self.orient
        self.Sg, self.Pg = sn * self.orient, pn * self.orient
        if not np.mean(np.diag(self.Pg)) > 0:
            raise ValueError("Nonpositive normal separation stiffness; verify the boundary discretization.")
        self.n = n
        self.s0 = np.sum(closed.tangent * closed.base_traction, axis=1)
        self.p0 = -np.sum(closed.normal * closed.base_traction, axis=1)
        # Irreversible tension cut-off (interface damage): a node whose compression reaches zero
        # loses its cohesion; friction remains if it re-closes. Set by follow(debond=True).
        self.debonded = np.zeros(n, bool)
        # event mode: bonded (not yet debonded) nodes are kept closed (zero gap); a bonded node
        # whose compression would become negative triggers a debond event at p = 0 (tension-crack
        # initiation: cohesion lost, friction kept, opening allowed by complementarity).
        self.event_mode = False
        # cohesion factor per node (1 = intact); a crack releases it gradually to 0 (follow2 release_steps)
        self.cfac = np.ones(n)
        # nodes treated as an always-open crack mouth (traction-free); penetration is still reported
        self.force_open = np.zeros(n, bool)
        # no tension cut-off, variant 'closed': the interface never opens (carries any tension); strength
        # c + tan(phi) <p> (tension does not reduce it). Set by follow2(tension="closed").
        self.always_closed = False
        # optional cohesive-zone softening (2026-12-06): an OPEN node keeps shear strength
        # c * max(0, 1 - gap/gc) (normal traction zero), so the strength is continuous at opening
        # instead of jumping c -> 0. None = plain tension cut-off.
        self.gc = None

    def _state(self, prev_t, prev_g, ut, ug):
        c = self.c
        L = c.length_scale
        jt, g = prev_t + L * ut, prev_g + L * ug
        s = self.s0 + c.shear_response @ jt + self.Sg @ g
        p = self.p0 + c.pressure_response @ jt + self.Pg @ g
        return jt, g, s, p

    def _residual_cz(self, law, prev_t, prev_g, ut, ug, lam, jacobian=False, pressure=0.):
        """Cohesive-zone form (self.gc set, self.cz True): strength is continuous in (gap, p),
        lim = lam (c ~debonded clip(1 - g/gc, 0, 1) + tan(phi) <p - pw>) for every node, and the
        normal complementarity min(g/L, (p-pw)/E) = 0 is smoothed (CHKS) with self.mu (mu = 0 exact)."""
        c, n = self.c, self.n
        E, L = c.stress_scale, c.length_scale
        jt, g, s, p = self._state(prev_t, prev_g, ut, ug)
        soft = np.clip(1 - g / self.gc, 0., 1.) * ~self.debonded
        strength = law.cohesion * soft + law.friction * np.maximum(p - pressure, 0)
        lim = lam * strength / E
        target = s / E - ut
        Rt = s / E - np.clip(target, -lim, lim)
        a, b = g / L, (p - pressure) / E
        r = np.sqrt((a - b) ** 2 + 4 * self.mu ** 2)
        Rn = .5 * (a + b - r)
        R = np.r_[Rt, Rn]
        if not jacobian:
            return R
        up, dn = target > lim, target < -lim
        St, Sg = c.shear_response * L / E, self.Sg * L / E
        Pt, Pg = c.pressure_response * L / E, self.Pg * L / E
        fr = (lam * law.friction * (p > pressure))[:, None]
        sgn = np.where(up, 1., np.where(dn, -1., 0.))[:, None]
        slide = (up | dn)[:, None]
        dsoft = np.where((g > 0) & (g < self.gc) & ~self.debonded, lam * law.cohesion * L / (self.gc * E), 0.)
        I = np.eye(n)
        Jtt = np.where(slide, St - sgn * fr * Pt, I)
        Jtg = np.where(slide, Sg - sgn * fr * Pg + sgn * np.diag(dsoft), 0.)
        rr = np.where(r > 0, (a - b) / np.maximum(r, 1e-300), np.where(a > b, 1., -1.))
        da, db = .5 * (1 - rr), .5 * (1 + rr)
        Jnt = db[:, None] * Pt
        Jng = da[:, None] * I + db[:, None] * Pg
        dl = np.where(up, -strength / E, np.where(dn, strength / E, 0.))
        J = np.block([[Jtt, Jtg], [Jnt, Jng]])
        return R, J, np.r_[dl, np.zeros(n)], (up | dn), g / L > b

    def residual(self, law, prev_t, prev_g, ut, ug, lam, jacobian=False, pressure=0.):
        if getattr(self, "cz", False):
            return self._residual_cz(law, prev_t, prev_g, ut, ug, lam, jacobian, pressure)
        c, n = self.c, self.n
        E, L = c.stress_scale, c.length_scale
        jt, g, s, p = self._state(prev_t, prev_g, ut, ug)
        closed = ((g / L <= (p - pressure) / E) | (self.event_mode & ~self.debonded) | self.always_closed) & ~self.force_open
        strength = law.cohesion * ~self.debonded * self.cfac + law.friction * np.maximum(p - pressure, 0)
        if self.gc:
            soft = np.clip(1 - g / self.gc, 0., 1.)
            ostr = law.cohesion * ~self.debonded * soft
            lim = np.where(closed, lam * strength / E, lam * ostr / E)
        else:
            lim = np.where(closed, lam * strength / E, 0.)
        target = s / E - ut
        Rt = s / E - np.clip(target, -lim, lim)
        Rn = np.where(closed, g / L, (p - pressure) / E)
        R = np.r_[Rt, Rn]
        if not jacobian:
            return R
        up, dn = target > lim, target < -lim
        St, Sg = c.shear_response * L / E, self.Sg * L / E
        Pt, Pg = c.pressure_response * L / E, self.Pg * L / E
        fr = (lam * law.friction * ((p > pressure) & closed))[:, None]
        sgn = np.where(up, 1., np.where(dn, -1., 0.))[:, None]
        slide = (up | dn)[:, None]
        I = np.eye(n)
        Jtt = np.where(slide, St - sgn * fr * Pt, I)
        Jtg = np.where(slide, Sg - sgn * fr * Pg, 0.)
        Jnt = np.where(closed[:, None], 0., Pt)
        Jng = np.where(closed[:, None], I, Pg)
        dl = np.where(up & closed, -strength / E, np.where(dn & closed, strength / E, 0.))
        if self.gc:
            o = ~closed
            dl = np.where(up & o, -ostr / E, np.where(dn & o, ostr / E, dl))
            dsoft = np.where(o & (g > 0) & (g < self.gc) & ~self.debonded, lam * law.cohesion * L / (self.gc * E), 0.)
            Jtg = Jtg + np.diag(sgn[:, 0] * dsoft)
        J = np.block([[Jtt, Jtg], [Jnt, Jng]])
        return R, J, np.r_[dl, np.zeros(n)], (up | dn), ~closed

    def first_slip_lambda(self, law, pressure=0.):
        strength = law.cohesion + law.friction * np.maximum(self.p0 - pressure, 0)
        return float(1 / np.min(strength / np.maximum(np.abs(self.s0), 1e-300)))

    def step(self, law, prev_t, prev_g, lam_prev, control, guess=None, tol=1e-9, max_iter=100, pressure=0., floor=None):
        if getattr(self, "cz", False) and getattr(self, "mu_path", None) and not getattr(self, "_in_mu", False):
            # smoothing continuation: mu_path ... -> 0; only the final mu = 0 solve is the reported state
            self._in_mu = True
            try:
                for mu in list(self.mu_path) + [0.]:
                    self.mu = mu
                    try:
                        x, lam_, its, sl, op_ = self.step(law, prev_t, prev_g, lam_prev, control, guess, tol, max_iter,
                                                          pressure, floor)
                        guess = (x, lam_)
                    except PathFailure:
                        if mu == 0.:
                            raise
                return x, lam_, its, sl, op_
            finally:
                self._in_mu = False
                self.mu = 0.
        n, L = self.n, self.c.length_scale
        x = np.zeros(2 * n) if guess is None else np.array(guess[0], float)
        lam = lam_prev if guess is None else float(guess[1])

        def full(x, lam):
            R, J, dl, slide, opened = self.residual(law, prev_t, prev_g, x[:n], x[n:], lam, True, pressure)
            if control[0] == "displacement":
                _, sigma, m = control
                gval = (sigma * np.mean(prev_t + L * x[:n]) - m) / L
                gx = np.r_[np.full(n, sigma / n), np.zeros(n)]
                gl = 0.
            elif control[0] == "linear":
                # linear constraint on the step increment (x in units of L, lambda):
                # cx . x + cl * (lam - lam_prev) = rhs   (pseudo-arc-length / node control)
                _, cx, cl, rhs = control
                gval = float(cx @ x + cl * (lam - lam_prev) - rhs)
                gx, gl = cx, cl
            else:
                _, ds, psi, _ = control
                dj = L * x[:n]
                a = np.sqrt(np.mean(dj ** 2) + (psi * (lam - lam_prev)) ** 2)
                gval = (a - ds) / L
                gx = np.r_[dj / n / max(a, 1e-300), np.zeros(n)]
                gl = psi ** 2 * (lam - lam_prev) / max(a, 1e-300) / L
            F = np.r_[R, gval]
            Jf = np.zeros((2 * n + 1, 2 * n + 1))
            Jf[:2 * n, :2 * n], Jf[:2 * n, -1], Jf[-1, :2 * n], Jf[-1, -1] = J, dl, gx, gl
            return F, Jf, slide, opened

        F, Jf, slide, opened = full(x, lam)
        norm = np.max(abs(F))
        merit = np.linalg.norm(F)  # line-search merit: 2-norm (smooth a.e.); convergence test: max-norm
        best = (norm, x, lam, slide, opened)
        nonmono = 0
        for it in range(max_iter):
            if norm <= tol:
                return x, lam, it, slide, opened
            try:
                d = np.linalg.solve(Jf, -F)
            except np.linalg.LinAlgError:
                d = np.linalg.lstsq(Jf, -F, rcond=None)[0]
            t = 1.
            while t > 1e-6:
                xn, ln = x + t * d[:-1], lam + t * d[-1]
                if ln > 0:
                    Fn, Jn, sn, on = full(xn, ln)
                    nn = np.max(abs(Fn))
                    mn = np.linalg.norm(Fn)
                    if mn < (1 - 1e-4 * t) * merit or nn <= tol:
                        break
                t *= .5
            else:
                # non-monotone fallback: full semi-smooth Newton step (the equations are piecewise
                # bilinear; full steps change the stick/slip/open sets), bounded by max_iter
                xn, ln = x + d[:-1], lam + d[-1]
                if not ln > 0:
                    raise PathFailure(f"line search failed at iteration {it}, residual {norm:.3e}")
                Fn, Jn, sn, on = full(xn, ln)
                nn = np.max(abs(Fn))
                mn = np.linalg.norm(Fn)
                nonmono += 1
                if nonmono > 30 or not np.isfinite(nn):
                    raise PathFailure(f"line search failed at iteration {it}, residual {norm:.3e}")
            x, lam, F, Jf, slide, opened, norm, merit = xn, ln, Fn, Jn, sn, on, nn, mn
            if getattr(self, "trace", None) is not None:
                self.trace.append((np.flatnonzero(slide).tolist(), np.flatnonzero(opened).tolist(), float(norm), float(lam)))
            if norm < best[0]:
                best = (norm, x, lam, slide, opened)
        if norm <= tol:
            # NOTE 2026-12-06 04:55: accepting stagnated iterates at the 1e-8 report floor was tried and
            # REJECTED: with dm ~1e-9 L it admitted spurious states (F 2.770 -> 0.056, 1 sliding node).
            return x, lam, max_iter, slide, opened
        if floor is not None and best[0] <= floor:
            # stagnation floor relative to the step (follow2 floor_accept): best iterate, re-checked by
            # finish() against the unchanged 1e-8 report thresholds
            return best[1], best[2], max_iter, best[3], best[4]
        raise PathFailure(f"no convergence in {max_iter} iterations, residual {norm:.3e}")

    def finish(self, law, prev_t, prev_g, x, lam, iterations=0, pressure=0.):
        c, n = self.c, self.n
        L, E = c.length_scale, c.stress_scale
        jt, g = prev_t + L * x[:n], prev_g + L * x[n:]
        z = c.bonded + c.response @ jt + self.normal_response @ g
        uu, tt = c.boundary.decode(z)
        uu = [v + o for v, o in zip(uu, c.boundary.u0)]
        tt = [v + o for v, o in zip(tt, c.boundary.t0)]
        for node, (a, i, b, j) in enumerate(c.pairs):
            uu[a][i] += c.tangent[node] * jt[node] + c.normal[node] * self.orient * g[node]
        it_ = np.array([tt[a][i] - c.boundary.t0[a][i] for a, i, b, j in c.pairs])
        dj = np.array([uu[a][i] - uu[b][j] for a, i, b, j in c.pairs])
        shear = np.sum(it_ * c.tangent, axis=1)
        comp = -np.sum(it_ * c.normal, axis=1)
        gap = self.orient * np.sum(dj * c.normal, axis=1)
        closed = ((gap / L <= (comp - pressure) / E) | (self.event_mode & ~self.debonded) | self.always_closed) & ~self.force_open
        red = law.reduced(1 / lam)
        ocap = red.cohesion * ~self.debonded * np.clip(1 - gap / self.gc, 0., 1.) if self.gc else 0.
        cap = np.where(closed, red.cohesion * ~self.debonded * self.cfac + red.friction * np.maximum(comp - pressure, 0), ocap)
        berr = np.linalg.norm(c.boundary.apply(uu, tt) - c.rhs)
        bscale = max(np.linalg.norm(c.rhs), np.linalg.norm(c.boundary.apply(c.boundary.u0, c.boundary.t0)),
                     L * np.finfo(float).eps)
        R = self.residual(law, prev_t, prev_g, x[:n], x[n:], lam, False, pressure)
        values = dict(boundary_relative=float(berr / bscale), constitutive_relative=float(np.max(abs(R))),
                      normal_jump_relative=float(np.max(np.abs(gap[closed]), initial=0) / L),
                      penetration_relative=float(max(0, -np.min(gap)) / L),
                      tension_relative=0. if self.always_closed else float(max(0, np.max(pressure - comp[closed], initial=0)) / E),
                      max_tension_kPa=float(max(0., -np.min(comp))),
                      open_traction_relative=float(np.max((np.hypot(shear, comp) if not self.gc else
                                                            np.hypot(np.maximum(abs(shear) - cap, 0), comp))[~closed], initial=0) / E),
                      open_nodes=int(np.count_nonzero(~closed)), iterations=iterations, message="semi-smooth Newton")
        values["converged"] = all(values[k] <= 1e-8 for k in (
            "boundary_relative", "constitutive_relative", "normal_jump_relative", "penetration_relative",
            "tension_relative", "open_traction_relative"))
        if any('equilibrium' in r for r in c.regions):
            from ..equilibrium import raw_defects
            values['equilibrium_compatibility']=raw_defects(c.regions,uu,tt)
        return ContactResult(uu, tt, jt, shear, comp, cap, abs(x[:n]) > 1e-8, values), gap

    def follow(self, law, *, mode="displacement", dm0=None, m_max=None, max_steps=300, grow=1.5,
               plateau_tol=1e-5, plateau_steps=4, psi=None, m_min=None, pressure=0., callback=None,
               debond=False, debond_tol=1e-5):
        n, L = self.n, self.c.length_scale
        sigma = -np.sign(np.sum(self.s0)) or 1.
        lam = self.first_slip_lambda(law, pressure)
        pt, pg = np.zeros(n), np.zeros(n)
        dm = dm0 or 1e-6 * L
        m_max = m_max or .5 * L
        psi = psi or 1e-3 * L
        m_min = 1e-4 * L if m_min is None else m_min
        last = (np.zeros(n), -1.)
        guess = None if mode == "displacement" else (np.zeros(2 * n), lam - .5 * dm / psi)
        steps, status, m = [], "STEP_CAP", 0.
        self.debonded[:] = False
        self.event_mode = bool(debond)
        self.events = []
        self.failures = []
        self.cz, self.gc = False, None
        self.always_closed = False
        tension_node = None
        last_p = self.p0.copy()
        dm_ok = dm
        while len(steps) < max_steps:
            control = ("displacement", sigma, m + dm) if mode == "displacement" else ("arclength", dm, psi, last)
            if dm >= 1e-8 * L:
                tension_node = None
            try:
                x, ln, its, slide, opened = self.step(law, pt, pg, lam, control, guess, pressure=pressure)
                if mode == "arclength" and steps and np.mean(L * x[:n] * last[0]) + psi ** 2 * (ln - lam) * last[1] < 0:
                    raise PathFailure("backward arc-length root")
                if mode == "arclength" and not steps and sigma * np.mean(x[:n]) < 0:
                    raise PathFailure("first arc-length step must increase the mean slip")
                if mode == "displacement" and dm > 1e-6 * L and sigma * np.mean(L * x[:n]) < .5 * dm:
                    raise PathFailure("no control progress")
                if self.event_mode:
                    _, _, _, ptry = self._state(pt, pg, x[:n], x[n:])
                    bonded = np.flatnonzero(~self.debonded)
                    neg = bonded[(ptry[bonded] - pressure) < 0]
                    if len(neg):
                        tension_node = int(neg[np.argmin(ptry[neg])])
                        raise PathFailure("bonded node in tension")
                result, gap = self.finish(law, pt, pg, x, ln, its, pressure)
                if not result.report["converged"]:
                    raise PathFailure("state failed the contact report")
            except PathFailure as error:
                self.failures.append(dict(after_step=len(steps), dm=float(dm), reason=str(error)))
                if debond and law.cohesion > 0 and dm < 1e-8 * L and tension_node is not None:
                    k = tension_node
                    self.debonded[k] = True
                    self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=int(k),
                                            compression_kPa_last=float(last_p[k]), reason=str(error)))
                    tension_node = None
                    dm = dm_ok
                    guess = None
                    continue
                dm *= .25
                guess = None if mode == "displacement" else (np.zeros(2 * n), lam - .5 * dm / psi * np.sign(last[1] or -1))
                if dm < 1e-12 * L:
                    status = f"FAILED: {error}"
                    break
                continue
            inc = (L * x[:n], ln - lam)
            xinc = x.copy()
            pt, pg, lam, last = result.jump.copy(), pg + L * x[n:], ln, inc
            m = float(sigma * np.mean(pt))
            last_p = result.compression.copy()
            dm_ok = dm
            rec = dict(debonded_nodes=int(self.debonded.sum()), F=1 / lam, lam=lam, mean_slip_m=m, max_slip_m=float(np.max(abs(pt))),
                       sliding_nodes=int(np.count_nonzero(slide & ~opened)), open_nodes=int(np.count_nonzero(opened)),
                       nodes=n, newton_iterations=its, step_control=dm, result=result, max_gap_m=float(np.max(pg)))
            steps.append(rec)
            if callback:
                callback(rec)
            dm = dm * (grow if its <= 6 else 1.)
            if mode == "arclength":
                scale = dm / max(np.sqrt(np.mean(inc[0] ** 2) + (psi * inc[1]) ** 2), 1e-300)
            else:
                scale = dm / max(abs(sigma * np.mean(inc[0])), 1e-300)
            guess = (xinc * scale, lam + inc[1] * scale)
            Fs = [s["F"] for s in steps]
            if len(Fs) > plateau_steps and m >= m_min:
                recent = np.array(Fs[-plateau_steps - 1:])
                mech = rec["sliding_nodes"] + rec["open_nodes"] == n
                if mech and np.max(abs(np.diff(recent))) / recent[-1] < plateau_tol:
                    status = "PLATEAU"
                    break
                k = int(np.argmax(Fs))
                if k < len(Fs) - plateau_steps and Fs[-1] < Fs[k] * (1 - plateau_tol):
                    status = "PEAK"
                    break
            if m >= m_max:
                status = "SLIP_CAP"
                break
        return steps, status


    def pivot_solve(self, law, prev_t, prev_g, lam, max_iter=400, pressure=0.):
        """Active-set pivoting at FIXED lambda (fallback when the semi-smooth Newton cycles, 2026-12-06).
        States per node: stick (no slip increment, gap 0), slide+/- (|shear| = lam*strength, gap 0), open (shear 0,
        compression 0). For a fixed state set the equations are linear in the slip/gap increments. Start from
        the state of the previous converged point; flip all violating nodes for the first 10 iterations
        (primal-dual active set), then only the most violated one (no revisiting of state sets).
        Returns (x, slide_mask, open_mask) with x in units of L, or None."""
        c, n = self.c, self.n
        L, E = c.length_scale, c.stress_scale
        S, Sg, P, Pg = c.shear_response, self.Sg, c.pressure_response, self.Pg
        s_now = self.s0 + S @ prev_t + Sg @ prev_g
        p_now = self.p0 + P @ prev_t + Pg @ prev_g
        cf = self.cfac * ~self.debonded
        cohesion=np.broadcast_to(law.cohesion,(n,))
        pressure=np.broadcast_to(np.asarray(pressure,float),(n,))
        strength = law.cohesion * cf + law.friction * np.maximum(p_now - pressure, 0)
        st = np.where(prev_g > 1e-12 * L, 3, np.where(np.abs(s_now) >= lam * strength * (1 - 1e-9),
                                                       np.where(s_now > 0, 1, 2), 0))  # 0 stick 1 slide+ 2 slide- 3 open
        st[self.force_open] = 3
        seen = set()
        tf = np.broadcast_to(law.friction,(n,))
        for it in range(max_iter):
            key = st.tobytes()
            if key in seen:
                self.pivot_info = dict(result="cycle", iterations=it)
                return None
            seen.add(key)
            A = np.zeros((2 * n, 2 * n))
            b = np.zeros(2 * n)
            op_ = st == 3
            A[np.flatnonzero(op_), :n] = S[op_]
            A[np.flatnonzero(op_), n:] = Sg[op_]
            b[:n][op_] = -s_now[op_]
            A[n + np.flatnonzero(op_), :n] = P[op_]
            A[n + np.flatnonzero(op_), n:] = Pg[op_]
            b[n:][op_] = -(p_now[op_] - pressure[op_])
            cl = ~op_
            A[n + np.flatnonzero(cl), n + np.flatnonzero(cl)] = 1.
            b[n:][cl] = -prev_g[cl]
            sk = st == 0
            A[np.flatnonzero(sk), np.flatnonzero(sk)] = 1.
            for code, sg in ((1, 1.), (2, -1.)):
                m = st == code
                if m.any():
                    idx = np.flatnonzero(m)
                    A[idx, :n] = S[m] - sg * lam * tf[m,None] * P[m]
                    A[idx, n:] = Sg[m] - sg * lam * tf[m,None] * Pg[m]
                    b[idx] = -(s_now[m] - sg * lam * (cohesion[m] * cf[m] + tf[m] * (p_now[m] - pressure[m])))
            try:
                x = np.linalg.solve(A, b)
            except np.linalg.LinAlgError:
                self.pivot_info = dict(result="singular", iterations=it)
                return None
            dj, dg = x[:n], x[n:]
            sh = s_now + S @ dj + Sg @ dg
            pr = p_now + P @ dj + Pg @ dg - pressure
            g = prev_g + dg
            lim = lam * (law.cohesion * cf + tf * np.maximum(pr, 0))
            v = np.zeros(n)
            new = st.copy()
            tolp, tolg = 1e-8 * E, 1e-8 * L  # same thresholds as the contact report (finish)
            m = (st == 3) & (g < -tolg); v[m] = -g[m] / L * E; new[m] = 0
            m = (st != 3) & (pr < -tolp) & ~self.force_open; v[m] = np.maximum(v[m], -pr[m]); new[m] = 3
            m = (st == 0) & (np.abs(sh) > lim + tolp); v[m] = np.maximum(v[m], np.abs(sh[m]) - lim[m])
            new[m & (sh > 0)] = 1; new[m & (sh <= 0)] = 2
            m = (st == 1) & (dj > 1e-13 * L); v[m] = np.maximum(v[m], dj[m] / L * E); new[m] = 0
            m = (st == 2) & (dj < -1e-13 * L); v[m] = np.maximum(v[m], -dj[m] / L * E); new[m] = 0
            if not (v > 0).any():
                self.pivot_info = dict(result="ok", iterations=it)
                return x / L, (st == 1) | (st == 2), st == 3
            self.pivot_info = dict(result="running", iterations=it, violations=int((v > 0).sum()),
                                   worst=int(np.argmax(v)), worst_kind=int(st[int(np.argmax(v))]))
            if it < 10:
                st = new
            else:
                i = int(np.argmax(v))
                st = st.copy()
                st[i] = new[i]
        return None

    def follow2(self, law, *, control="arclength", ds0=None, max_steps=400, grow=1.2, plateau_tol=1e-5,
                plateau_steps=4, m_max=None, m_min=None, pressure=0., callback=None, debond=False,
                psi_bounds=(1e-8, 1e8), tol=1e-9, node=None, unknown_scale=False, floor_accept=False, gc=None, cz=False, mu_path=(), branch_guard=False, gap_weight=1., crack_on_cycle=False,
                first_load=False, ds_max=None, restart_after_crack=False, release_steps=0,
                open_mouth=False, rel_control=False, pivot_fallback=False,
                tension="cutoff", pivot_march=None, mech_switch=False, sec_ratio_max=10., sec_cap_neg_only=True):
        """Path following v2 (2026-12-06).

        control:
          "arclength"  Keller pseudo-arc-length: linear constraint  t . (dx, dlam)_W = ds  with t the
                       previous converged secant, W-norm  |v|^2 = mean(dx_t^2) + mean(dx_g^2) + psi^2 dlam^2
                       (gap increments included), psi = rms(slip increment)/|dlam| of the previous step
                       (slip/F scaling), clipped to psi_bounds. The constraint is linear, so there is one
                       root, and it passes turning points (snap-back in mean slip or in F).
          "node"       displacement control on the signed slip of one node (default: the node with the
                       largest slip after the first step, normally the toe).
          "mean"       displacement control on mean slip (as follow()).
        Step growth <= grow (1.2) when Newton converges in <= 6 iterations; the first step is always
        mean-slip displacement control (establishes the secant). unknown_scale: Newton tolerance is
        additionally tightened to 1e-3 * step size (in L units) so that the stick residual (= slip
        increment) stays small relative to the step. floor_accept: when Newton stagnates, its best
        iterate is accepted if its residual <= min(1e-8, 1e-3 * step) (step-relative, so tiny steps
        cannot admit spurious states as in the rejected 04:55 experiment); finish() still applies the
        1e-8 report thresholds.
        """
        n, L = self.n, self.c.length_scale
        # tension handling (2026-12-06): "cutoff" (default, no tensile strength, opening at p = 0);
        # "closed" (never opens, strength c + tan(phi)<p>); "mc_cap" (Mohr-Coulomb with the tension cut at the
        # apex: closed while p >= -c cot(phi), strength c + tan(phi) p = tan(phi)(p + c cot(phi)), opening at the
        # apex with normal traction -c cot(phi) and zero shear; implemented exactly as law (0, tan phi) with
        # the reference pressure shifted by -c cot(phi); the apex is invariant under strength reduction).
        self.always_closed = tension == "closed"
        self.tension_mode = tension
        if tension == "mc_cap" and law.cohesion > 0 and law.friction > 0:
            pressure = pressure - law.cohesion / law.friction
            law = type(law)(0., law.friction)
        sigma = -np.sign(np.sum(self.s0)) or 1.
        lam = self.first_slip_lambda(law, pressure)
        pt, pg = np.zeros(n), np.zeros(n)
        ds = (ds0 or 1e-6 * L) / L  # in L units
        m_max = m_max or .5 * L
        m_min = 1e-4 * L if m_min is None else m_min
        steps, status, m = [], "STEP_CAP", 0.
        self.debonded[:] = False
        self.event_mode = bool(debond)
        self.events, self.failures = [], []
        # arc-length step vs previous secant (2026-12-06 arcstart): ratio ds / |secant|_W of every arc-length step and
        # the steps where ds was capped to sec_ratio_max * |secant|_W (kept out of self.events on purpose)
        self.arc_ratios, self.ds_caps = [], []
        self.gc = gc
        self.cz, self.mu_path, self.mu = bool(cz and gc), tuple(mu_path), 0.
        tension_node = None
        sec = None  # previous secant (x, dlam)
        psi = None
        last_p = self.p0.copy()
        guess = None
        k_node = node
        dlam0 = -1e-3 * lam
        flipped = False
        self.cfac = np.ones(n)
        self.force_open[:] = False
        release = None  # (node, current factor, decrement) while a crack is being released at fixed F
        # pivot_march = (h0, hmin, hmax): once the arc-length Newton fails and active-set pivoting succeeds, keep
        # marching F upward by pivoting at lambda*(1-h) (h doubled after a success up to hmax, halved after a
        # failure down to hmin); no solution even at hmin -> status PIVOT_LIMIT (limit bracketed within hmin).
        # None (default): the previous behaviour (one try at lambda*(1-+1e-4), then the usual step reduction).
        pv_h, pv_only = (pivot_march[0] if pivot_march else 1e-4), False
        while len(steps) < max_steps:
            if sec is not None and not (np.sqrt(np.mean(sec[0] ** 2)) > 0 and abs(sec[1]) > 0):
                sec = None  # degenerate secant (no slip or no lambda change): re-seed with mean-slip control
            if release is not None:
                # crack release homotopy at fixed lambda: cohesion factor of the cracked node lowered by
                # 'dec' in this step (load control with dlam = 0)
                ri, rf, dec = release
                self.cfac[ri] = max(rf - dec, 0.)
                ctl = ("linear", np.zeros(2 * n), 1., 0.)
            elif sec is None and first_load:
                # first step: load control (lambda prescribed, slips free), well posed below the limit
                ctl = ("linear", np.zeros(2 * n), 1. / dlam0, 1.)
            elif sec is None or control == "mean":
                cx = np.r_[np.full(n, sigma / n), np.zeros(n)]
                ctl, w = ("linear", cx, 0., ds), None
            elif control == "node":
                cx = np.zeros(2 * n)
                cx[k_node] = sigma
                ctl = ("linear", cx, 0., ds)
            else:
                xs, dl = sec
                rms = np.sqrt(np.mean(xs[:n] ** 2))
                psi = float(np.clip(rms / max(abs(dl), 1e-300), *psi_bounds))
                wv = np.r_[np.ones(n), np.full(n, gap_weight ** 2)]
                nrm = np.sqrt(np.mean(xs[:n] ** 2) + gap_weight ** 2 * np.mean(xs[n:] ** 2) + (psi * dl) ** 2)
                tx, tl = xs / nrm, dl / nrm
                ratio = ds / max(nrm, 1e-300)
                self.arc_ratios.append(float(ratio))
                if sec_ratio_max and ratio > sec_ratio_max and (not sec_cap_neg_only or not lam + tl * ds > 0):
                    # arcstart fix (2026-12-06): the predictor (tx, tl) * ds extrapolates the previous secant by the
                    # factor ds / |secant|_W. After a step that was NOT arc-length controlled (first load step, active-set
                    # pivot step, crack restart) the secant can be orders of magnitude shorter than ds (fine end panels:
                    # one sliding node, rms over all nodes), and the predicted lambda change tl * ds then exceeds lambda
                    # itself (negative lambda predictor -> "line search failed at iteration 0"). Cap ds to
                    # sec_ratio_max * |secant|_W; ds then grows again by 'grow' per converged step.
                    # sec_cap_neg_only (variant B): cap only when the uncapped predictor lambda would be <= 0
                    # (previously successful paths stay bit-identical).
                    self.ds_caps.append(dict(after_step=len(steps), ds_before=float(ds * L), ds_after=float(sec_ratio_max * nrm * L),
                                             secant_W=float(nrm * L), lam=float(lam), lam_pred_uncapped=float(lam + tl * ds)))
                    ds = sec_ratio_max * nrm
                ctl = ("linear", wv * tx / n, psi ** 2 * tl, ds)
                if guess is None:
                    guess = (tx * ds, lam + tl * ds)
            if rel_control and ctl[3] not in (0., 1.):
                # control equation relative to the step (cx.x/ds - 1): a tiny step can never be met by
                # the zero increment within the absolute tolerance
                ctl = ("linear", ctl[1] / ctl[3], ctl[2] / ctl[3], 1.)
            if ds >= 1e-8:
                tension_node = None
            step_tol = min(tol, 1e-3 * ds) if unknown_scale else tol
            if crack_on_cycle:
                self.trace = []
            try:
                if pv_only and release is None:
                    raise PathFailure("no convergence: pivot march (Newton skipped)")
                x, ln, its, slide, opened = self.step(law, pt, pg, lam, ctl, guess, tol=step_tol, pressure=pressure,
                                                      floor=min(1e-8, 1e-3 * ds) if floor_accept else None)
                if branch_guard and sec is not None:
                    # loading-branch guard: the arc-length root must keep slipping forward (mean slip not
                    # decreasing) with at least one sliding node; otherwise it is an elastic unloading root
                    if sigma * np.mean(x[:n]) < 0 or not np.any(slide & ~opened):
                        raise PathFailure("arc-length root unloads (branch guard)")
                if self.event_mode:
                    _, _, _, ptry = self._state(pt, pg, x[:n], x[n:])
                    bonded = np.flatnonzero(~self.debonded)
                    neg = bonded[(ptry[bonded] - pressure) < 0]
                    if len(neg):
                        tension_node = int(neg[np.argmin(ptry[neg])])
                        raise PathFailure("bonded node in tension")
                if not (np.isfinite(ln) and ln > 0):
                    raise PathFailure(f"non-positive load factor lambda={ln:.3g}")
                result, gap = self.finish(law, pt, pg, x, ln, its, pressure)
                if not result.report["converged"]:
                    raise PathFailure("state failed the contact report")
            except PathFailure as error:
                self.failures.append(dict(after_step=len(steps), ds=float(ds * L), reason=str(error)))
                if (mech_switch and control == "arclength" and steps
                        and steps[-1]["sliding_nodes"] + steps[-1]["open_nodes"] == n
                        and str(error).startswith(("arc-length root unloads", "no convergence", "line search"))):
                    # mech_switch: the whole surface already slides and the arc-length step fails or its root turns
                    # back (limit point): continue under mean-slip displacement control (F free), well posed on a
                    # plateau or a softening branch. Checked before the pivot fallback, whose fixed-F candidates
                    # would give an elastic unloading (all-stick) state here.
                    control = "mean"
                    self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=None,
                                            reason=f"mechanism formed, arc-length step failed ({str(error)[:30]}): switch to mean-slip control"))
                    guess = None
                    continue
                if pivot_fallback and not (mech_switch and control == "mean") and str(error).startswith(("no convergence", "line search")):
                    # active-set pivoting at a prescribed lambda: the step's own lambda for fixed-lambda steps
                    # (load control / release); for arc-length steps a small load step F*(1+1e-4), else F*(1-1e-4)
                    if not ctl[1].any():
                        cands = [lam + (ctl[3] / ctl[2] if ctl[2] else 0.)]
                    elif pivot_march:
                        cands, h_ = [], pv_h
                        while h_ >= pivot_march[1] * (1 - 1e-12):
                            cands.append(lam * (1 - h_))
                            h_ *= .5
                    else:
                        cands = [lam * (1 - 1e-4), lam * (1 + 1e-4)]
                    pv = None
                    for lam_t in cands:
                        pv = self.pivot_solve(law, pt, pg, lam_t, pressure=pressure)
                        if pv is not None:
                            break
                    if pivot_march and ctl[1].any():
                        if pv is None:
                            status = f"PIVOT_LIMIT: no state at F*(1+{pivot_march[1]:.0e}) above F={1 / lam:.9g}"
                            break
                        pv_h, pv_only = min(2 * (1 - lam_t / lam), pivot_march[2]), True
                    if pv is not None:
                        x, slide, opened = pv
                        result, gap = self.finish(law, pt, pg, x, lam_t, -1, pressure)
                        if result.report["converged"]:
                            self.events.append(dict(after_step=len(steps), F=1 / lam_t, node=None,
                                                    reason="fixed-lambda step solved by active-set pivoting"))
                            ln, its = lam_t, -1
                            pivot_ok = True
                        else:
                            pivot_ok = False
                    else:
                        pivot_ok = False
                else:
                    pivot_ok = False
                if pivot_ok:
                    pass
                elif crack_on_cycle and law.cohesion > 0 and str(error).startswith("no convergence") and self.trace:
                    # crack front: a still-bonded node toggling closed <-> open while Newton cycles sits at
                    # p = 0 where the tension cut-off strength jumps (c -> 0). It cracks: cohesion lost
                    # (irreversible), friction kept; then the same step is retried (no step reduction).
                    tog = collections.Counter()
                    for a, b in zip(self.trace[-60:], self.trace[-59:]):
                        for i in set(a[1]) ^ set(b[1]):
                            tog[i] += 1
                    if open_mouth:
                        # an already cracked node that still toggles: treat it as an always-open crack mouth
                        mouth = [i for i, c_ in tog.most_common() if c_ >= 4 and self.debonded[i] and not self.force_open[i]]
                        if mouth and release is None:
                            i = int(mouth[0])
                            self.force_open[i] = True
                            self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=i,
                                                    toggles=int(tog[i]), reason="cracked node still toggling: always-open crack mouth"))
                            guess = None
                            if restart_after_crack:
                                sec, first_load, dlam0, flipped = None, True, -1e-3 * lam, False
                            continue
                    cand = [i for i, c_ in tog.most_common() if c_ >= 4 and not self.debonded[i]]
                    if cand and release is None:
                        i = int(cand[0])
                        if release_steps:
                            release = (i, 1., 1. / release_steps)
                        else:
                            self.debonded[i] = True
                        self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=i,
                                                toggles=int(tog[i]), compression_kPa_last=float(last_p[i]),
                                                reason="crack at cycling opening front"))
                        guess = None
                        if restart_after_crack:
                            sec, first_load, dlam0, flipped = None, True, -1e-3 * lam, False
                        continue
                if not pivot_ok:
                    if debond and law.cohesion > 0 and ds < 1e-8 and tension_node is not None:
                        k = tension_node
                        self.debonded[k] = True
                        self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=int(k),
                                                compression_kPa_last=float(last_p[k]), reason=str(error)))
                        tension_node = None
                        ds = ds_ok
                        guess = None
                        continue
                    if release is not None:
                        ri, rf, dec = release
                        self.cfac[ri] = rf
                        if dec > 1e-4:
                            release = (ri, rf, dec * .5)
                            guess = None
                            continue
                        # no equilibrium at this F while releasing: the crack snaps; finish it instantly and
                        # re-seed with a load step (F up, else F down)
                        self.cfac[ri] = 0.
                        self.debonded[ri] = True
                        self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=ri,
                                                cohesion_factor_at_snap=float(rf), reason="release stalled: crack snaps"))
                        release = None
                        sec, first_load, dlam0, flipped = None, True, -1e-3 * lam, False
                        guess = None
                        continue
                    ds *= .25
                    if sec is None and first_load:
                        dlam0 *= .25
                        if restart_after_crack and abs(dlam0) < 1e-9 * lam and dlam0 < 0 and not flipped and steps:
                            dlam0, flipped = 1e-3 * lam, True
                            self.events.append(dict(after_step=len(steps), F=1 / lam, mean_slip_m=m, node=None,
                                                    reason="no equilibrium at higher F: load step with F decreasing"))
                    guess = None
                    if ds < 1e-12 or abs(dlam0) < 1e-12 * lam:
                        status = f"FAILED: {error}"
                        break
                    continue
            was_release = release is not None
            if was_release:
                ri, rf, dec = release
                nf = self.cfac[ri]
                if nf <= 0.:
                    self.debonded[ri] = True
                    self.events.append(dict(after_step=len(steps), F=1 / ln, node=ri, reason="crack released at fixed F"))
                    release = None
                else:
                    release = (ri, nf, dec)
            if not was_release:
                sec = (x.copy(), ln - lam)
            pt, pg, lam = result.jump.copy(), pg + L * x[n:], ln
            if k_node is None:
                k_node = int(np.argmax(abs(pt)))
            m = float(sigma * np.mean(pt))
            last_p = result.compression.copy()
            ds_ok = ds
            rec = dict(debonded_nodes=int(self.debonded.sum()), F=1 / lam, lam=lam, mean_slip_m=m,
                       max_slip_m=float(np.max(abs(pt))), control_node=k_node, psi=psi,
                       sliding_nodes=int(np.count_nonzero(slide & ~opened)), open_nodes=int(np.count_nonzero(opened)),
                       nodes=n, newton_iterations=its, step_control=ds * L, result=result, max_gap_m=float(np.max(pg)), gap=pg.copy(), cohesion_factor=self.cfac.copy(), debonded=self.debonded.copy(),
                       slide_mask=np.asarray(slide & ~opened, bool).copy(), open_mask=np.asarray(opened, bool).copy())
            steps.append(rec)
            if callback:
                callback(rec)
            ds = ds * (grow if its <= 6 else (1. if its <= 15 else .7))
            if ds_max is not None:
                ds = min(ds, ds_max / L)
            guess = None if control != "arclength" or sec is None else None
            Fs = [r["F"] for r in steps]
            if len(Fs) > plateau_steps and m >= m_min:
                recent = np.array(Fs[-plateau_steps - 1:])
                mech = rec["sliding_nodes"] + rec["open_nodes"] == n
                if mech and np.max(abs(np.diff(recent))) / recent[-1] < plateau_tol:
                    status = "PLATEAU"
                    break
                k = int(np.argmax(Fs))
                if k < len(Fs) - plateau_steps and Fs[-1] < Fs[k] * (1 - plateau_tol):
                    status = "PEAK"
                    break
            if m >= m_max:
                status = "SLIP_CAP"
                break
        return steps, status
