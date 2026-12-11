"""Coulomb contact on one closed conforming 2D interface.

The bonded boundary map enforces traction action/reaction. A prescribed
tangential jump on side A supplies the extra term in the elastic equations.
Eliminating the elastic unknowns gives the interface traction vs. jump map.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import root

from ..gravity import boundary_rhs
from ..model import BoundaryActions


@dataclass(frozen=True)
class Coulomb:
    cohesion: float
    friction: float

    def __post_init__(self):
        c, f = np.broadcast_arrays(np.asarray(self.cohesion, float), np.asarray(self.friction, float))
        if c.ndim > 1 or not np.isfinite(c).all() or not np.isfinite(f).all() or np.any(c < 0) or np.any(f < 0):
            raise ValueError("Coulomb cohesion and tan(phi) must be finite nonnegative scalars or nodal fields.")
        if c.ndim:
            c, f = c.copy(), f.copy()
            c.setflags(write=False); f.setflags(write=False)
            object.__setattr__(self, 'cohesion', c)
            object.__setattr__(self, 'friction', f)
        else:
            object.__setattr__(self, 'cohesion', float(c))
            object.__setattr__(self, 'friction', float(f))

    def reduced(self, factor):
        if not np.isfinite(factor) or factor <= 0:
            raise ValueError("Positive finite strength reduction factor required.")
        return Coulomb(self.cohesion / factor, self.friction / factor)

    def strength(self, compression, pore_pressure=0):
        return self.cohesion + self.friction * np.maximum(np.asarray(compression) - pore_pressure, 0)


@dataclass
class ContactResult:
    displacement: list
    traction: list
    jump: np.ndarray
    shear: np.ndarray
    compression: np.ndarray
    capacity: np.ndarray
    sliding: np.ndarray
    report: dict


class ClosedInterface:
    """Dense reference response for one internal cut with zero normal jump."""

    def _select_pairs(self, model, action):
        legacy = (len(model.get('interfaces', [])) == 1 and len(model.get('regions', [])) == 2
                  and not any('contact' in i for i in model['interfaces']))
        self.pairs = action.pairs if legacy else [p for p in action.pairs if p[1] in action.regions[p[0]]['contact_nodes']]
        if not self.pairs:
            raise ValueError('Mark at least one interface contact=true in a layered model.')
        selected = {(a, i) for a, i, b, j in self.pairs}
        self.interface_groups = [g for g in action.groups if g[0] == 'interface' and g[1][0] in selected]

    def __init__(self, model, backend=None):
        # backend: "dense" (default, original arithmetic) or the opt-in fast builds of fmm_contact.py
        # ("gravity_fmm", "fmm"); also selectable by the environment variable DD_BEM_BACKEND.
        from .fmm_contact import selected_backend
        self.backend = selected_backend(backend)
        if self.backend != "dense":
            self._init_fast(model)
            return
        interfaces = model.get("interfaces", [])
        if (model.get("dimension") != 2 or model.get("state", "plane_strain") != "plane_strain"
                or not interfaces or len(model.get("regions", [])) < 2):
            raise ValueError("Closed contact requires plane-strain regions and conforming interfaces.")
        import copy
        model=copy.deepcopy(model)
        model['solver']=dict(model.get('solver',{}),backend='dense')
        self.boundary = action = BoundaryActions.from_model(model)
        self._select_pairs(model, action)
        self.regions = action.regions
        if any(region["selection"]["selected"] != "dense" for region in self.regions):
            raise ValueError("The contact Schur response currently requires dense boundary operators.")
        self.normal = np.array([self.regions[a]["mesh"].normal[i] for a, i, b, j in self.pairs])
        self.tangent = self.normal[:, [1, 0]] * [-1, 1]
        self.count = len(self.normal)
        self.stress_scale = max(region["mat"].E for region in self.regions)
        self.length_scale = max(region["mesh"].scale for region in self.regions)
        self.stiffness = self.stress_scale / self.length_scale
        matrix = np.column_stack([action.matvec(column) for column in np.eye(action.n)])
        self.factor = lu_factor(matrix)
        from ..equilibrium import balance_rhs
        from ..body_patches import boundary_rhs as patch_rhs
        gravity = [balance_rhs(region, (patch_rhs(region) if 'body_patches' in region else boundary_rhs(region["mesh"], region["mat"]))[0]) for region in self.regions]
        self.rhs = np.concatenate([value.ravel() for value in gravity])
        self.bonded = lu_solve(self.factor, self.rhs - action.apply(action.u0, action.t0))
        jump_rhs = np.zeros((action.n, self.count))
        for col, (a, i, b, j) in enumerate(self.pairs):
            op = self.regions[a]["op"]
            start, end = action.offsets[a:a+2]
            jump_rhs[start:end, col] = op.Hmatrix[:, 2*i:2*i+2] @ self.tangent[col]
        self.response = lu_solve(self.factor, -jump_rhs)
        interface_groups = self.interface_groups
        columns = np.array([c for _, _, c, _ in interface_groups])
        scales = np.array([scale for _, _, _, scale in interface_groups])
        rows = columns[:, None] + [2, 3]
        self.base_traction = self.bonded[rows] * scales[:, None]
        influence = self.response[rows] * scales[:, None, None]
        self.shear_response = np.einsum("ni,nik->nk", self.tangent, influence)
        self.pressure_response = -np.einsum("ni,nik->nk", self.normal, influence)

    def jump_response(self, directions):
        """Response of the bonded solution to unit nodal jumps along ``directions`` (count x 2)."""
        if self.backend != "dense":
            return self.linear.jump_response(directions)
        action = self.boundary
        rhs = np.zeros((action.n, self.count))
        for col, (a, i, b, j) in enumerate(self.pairs):
            op = self.regions[a]["op"]
            start, end = action.offsets[a:a+2]
            rhs[start:end, col] = op.Hmatrix[:, 2*i:2*i+2] @ directions[col]
        return lu_solve(self.factor, -rhs)

    def _init_fast(self, model):
        """Opt-in backends (fmm_contact.py); same quantities as the dense build, different linear algebra."""
        import copy
        import time
        from . import fmm_contact as fc
        timing = {}
        t0 = time.perf_counter()
        interfaces = model.get("interfaces", [])
        if (model.get("dimension") != 2 or model.get("state", "plane_strain") != "plane_strain"
                or not interfaces or len(model.get("regions", [])) < 2):
            raise ValueError("Closed contact requires plane-strain regions and conforming interfaces.")
        model = copy.deepcopy(model)
        if self.backend == "fmm":
            model["solver"] = fc.operator_settings()
        elif self.backend == "auto":
            model["solver"] = fc.auto_settings()
        else:
            model["solver"] = dict(backend="dense")
        self.boundary = action = BoundaryActions.from_model(model)
        self._select_pairs(model, action)
        self.regions = action.regions
        timing["operator_s"] = time.perf_counter() - t0
        self.normal = np.array([self.regions[a]["mesh"].normal[i] for a, i, b, j in self.pairs])
        self.tangent = self.normal[:, [1, 0]] * [-1, 1]
        self.count = len(self.normal)
        self.stress_scale = max(region["mat"].E for region in self.regions)
        self.length_scale = max(region["mesh"].scale for region in self.regions)
        self.stiffness = self.stress_scale / self.length_scale
        t = time.perf_counter()
        self.linear = fc.FastLinear(self, self.backend)
        self.factor = None
        timing["system_s"] = time.perf_counter() - t
        t = time.perf_counter()
        gravity = [fc.gravity_rhs(region) for region in self.regions]
        self.gravity_reports = [g[1] for g in gravity]
        timing["gravity_s"] = time.perf_counter() - t
        self.rhs = np.concatenate([value[0].ravel() for value in gravity])
        t = time.perf_counter()
        self.bonded, self.response = self.linear.solve_bonded_and_jump(
            self.rhs - action.apply(action.u0, action.t0), self.tangent)
        timing["solve_s"] = time.perf_counter() - t
        interface_groups = self.interface_groups
        columns = np.array([c for _, _, c, _ in interface_groups])
        scales = np.array([scale for _, _, _, scale in interface_groups])
        rows = columns[:, None] + [2, 3]
        self.base_traction = self.bonded[rows] * scales[:, None]
        influence = self.response[rows] * scales[:, None, None]
        self.shear_response = np.einsum("ni,nik->nk", self.tangent, influence)
        self.pressure_response = -np.einsum("ni,nik->nk", self.normal, influence)
        timing["total_s"] = time.perf_counter() - t0
        self.fast_report = dict(timing=timing, **self.linear.stats)

    def solve(self, law, *, previous_jump=None, pore_pressure=0, xtol=1e-10):
        """Return a trial without mutating the accepted slip history.

        Positive jump is side A relative to B along tangent. Shear on side A
        opposes the slip increment. Unsupported tension is diagnosed as an
        unresolved closed-contact trial. ``xtol`` is the nonlinear solver step
        tolerance (default 1e-10, unchanged).
        """
        previous = np.zeros(self.count) if previous_jump is None else np.asarray(previous_jump, dtype=float)
        pressure = np.broadcast_to(np.asarray(pore_pressure, dtype=float), (self.count,))
        if (previous.shape != (self.count,) or not np.isfinite(previous).all()
                or not np.isfinite(pressure).all() or np.any(pressure < 0)):
            raise ValueError("Finite interface history and nonnegative pore pressure required.")
        base_shear = np.sum(self.tangent * self.base_traction, axis=1)
        base_pressure = -np.sum(self.normal * self.base_traction, axis=1)
        shear_jac = self.shear_response / self.stiffness
        pressure_jac = self.pressure_response / self.stiffness
        identity = np.eye(self.count)

        def residual(increment, jacobian=False):
            jump = previous + self.length_scale * increment
            compression = base_pressure + self.pressure_response @ jump
            shear = base_shear + self.shear_response @ jump
            target = shear / self.stress_scale - increment
            limit = law.strength(compression, pressure) / self.stress_scale
            if jacobian:
                limit_jac = np.broadcast_to(law.friction, (self.count,))[:, None] * (compression > pressure)[:, None] * pressure_jac
                return np.where((target > limit)[:, None], shear_jac - limit_jac,
                                np.where((target < -limit)[:, None], shear_jac + limit_jac, identity))
            return shear / self.stress_scale - np.clip(target, -limit, limit)

        start = np.zeros(self.count)
        if np.max(abs(residual(start))) <= 1e-10:
            increment, message, evaluations = start, "previous jump satisfies the equations", 1
        else:
            solved = root(residual, start, jac=lambda value: residual(value, jacobian=True),
                          options={"xtol": xtol})
            increment, message, evaluations = solved.x, str(solved.message), solved.nfev
        jump = previous + increment * self.length_scale
        z = self.bonded + self.response @ jump
        uu, tt = self.boundary.decode(z)
        uu = [value + offset for value, offset in zip(uu, self.boundary.u0)]
        tt = [value + offset for value, offset in zip(tt, self.boundary.t0)]
        for node, (a, i, b, j) in enumerate(self.pairs):
            uu[a][i] += self.tangent[node] * jump[node]

        interface_t = np.array([tt[a][i] - self.boundary.t0[a][i] for a, i, b, j in self.pairs])
        displacement_jump = np.array([uu[a][i] - uu[b][j] for a, i, b, j in self.pairs])
        shear = np.sum(interface_t * self.tangent, axis=1)
        compression = -np.sum(interface_t * self.normal, axis=1)
        capacity = law.strength(compression, pressure)
        boundary_error = np.linalg.norm(self.boundary.apply(uu, tt) - self.rhs)
        boundary_scale = max(np.linalg.norm(self.rhs), np.linalg.norm(self.boundary.apply(
            self.boundary.u0, self.boundary.t0)), self.length_scale * np.finfo(float).eps)
        values = dict(boundary_relative=float(boundary_error / boundary_scale),
                      constitutive_relative=float(np.max(abs(residual(increment)))),
                      normal_jump_relative=float(np.max(abs(np.sum(displacement_jump * self.normal, axis=1))) / self.length_scale),
                      tension_relative=float(max(0, np.max(pressure - compression)) / self.stress_scale),
                      iterations=evaluations, message=message)
        # A passing interface trial still requires independent force and
        # stability checks at the benchmark level.
        values["converged"] = all(values[key] <= 1e-8 for key in (
            "boundary_relative", "constitutive_relative", "normal_jump_relative", "tension_relative"))
        if any('equilibrium' in r for r in self.regions):
            from ..equilibrium import raw_defects
            values['equilibrium_compatibility'] = raw_defects(self.regions, uu, tt)
        return ContactResult(uu, tt, jump, shear, compression, capacity,
                             abs(increment) > 1e-8, values)
