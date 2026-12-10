"""Interior stress for straight 2D panels, with P7 far-field translations."""
import numpy as np

from ..gravity_fmm import GravityFMM
from ..material import gradients
from ..source_fmm import SourceFMM
from ..source_tree import SourceTargetPlan


class _DoubleLayerGradient(SourceFMM):
    def __init__(self, plan, material, normal_axis, **options):
        super().__init__(plan, material, mode="gradient",
                         source_kind=f"elastic_double_layer_normal_{normal_axis}", **options)
        self.normal_axis = normal_axis

    def translation(self, target, source):
        # The P7 transfer/collocation maps are shared. This M2L kernel is
        # minus the target derivative of Kelvin traction for a unit normal.
        x = target.half * self.cheb.grid
        y = source.center - target.center + source.half * self.cheb.grid
        normal = np.broadcast_to(np.eye(2)[self.normal_axis], y.shape)
        derivative = np.array([-gradients(point, y, normal, self.mat)[1] for point in x])
        return np.ascontiguousarray(derivative.transpose(0, 2, 4, 1, 3)).reshape(
            self.q * self.out, self.q * self.d)


def _integrate(mesh, mat, panel, targets, u, t, abscissa, weights, gravity, reference):
    y, jacobian, normal = mesh.geometry(panel, abscissa)
    shape = mesh.shape(abscissa)
    uq, tq = shape @ u, shape @ t
    ng = len(y)
    x = np.repeat(targets, ng, axis=0)
    source = np.tile(y, (len(targets), 1))
    n = np.tile(normal, (len(targets), 1))
    du, dt = gradients(x, source, n, mat)
    du = du.reshape(-1, ng, 2, 2, 2)
    dt = dt.reshape(du.shape)
    displacement = uq - reference[:, None, :]
    value = np.einsum("aqijl,qj->aqil", du, tq) - np.einsum("aqijl,aqj->aqil", dt, displacement)
    if gravity and mat.gamma:
        rn = np.einsum("aqi,qi->aq", y - targets[:, None, :], normal)
        value += rn[..., None, None] * np.einsum("aqijl,j->aqil", du, mat.body_force)
    return np.einsum("q,aqil->ail", weights * jacobian, value)


def _to_stress(mat, gradient):
    return mat.stress((gradient + gradient.swapaxes(-1, -2)) / 2)


def interior_stress(points, mesh, material, u, t, *, backend="direct", p=8, theta=.35,
                    check_inside=True):
    """Return (stress, diagnostics) using a two-refinement quadrature check.

    check_inside may be disabled for inputs whose interior membership has
    already been checked geometrically. Stress tolerance is 1e-3 kPa total,
    as in the existing interior evaluator. Far approximation has a separate
    error budget and requires verification against the direct backend.
    """
    if getattr(mesh,'requires_body_patch_sources',False):raise ValueError('Interior evaluation of body patches is not implemented; boundary results only.')
    points, u, t = map(lambda value: np.asarray(value, dtype=float), (points, u, t))
    if (mesh.dimension != 2 or material.dimension != 2 or material.state != "plane_strain"
            or points.ndim != 2 or points.shape[1] != 2 or not len(points)
            or u.shape != mesh.x.shape or t.shape != mesh.x.shape
            or not all(np.isfinite(value).all() for value in (points, u, t))
            or backend not in ("direct", "fmm")):
        raise ValueError("Finite plane-strain targets and matching boundary fields required.")
    origin = mesh.vertices[0]
    local = mesh.recentered()
    panels = local.curves
    delta = panels[:, -1] - panels[:, 0]
    if panels.shape[1] == 3 and not np.allclose(
        panels[:, 1], (panels[:, 0] + panels[:, -1]) / 2, rtol=0, atol=1e-12 * mesh.scale
    ):
        raise ValueError("Slip-surface stress evaluation requires straight panels.")
    targets = points - origin
    if check_inside and not all(local.inside(point) for point in targets):
        raise ValueError("Stress targets must lie inside the region.")
    k = local.nfield
    panels_u, panels_t = u.reshape(-1, k, 2), t.reshape(-1, k, 2)
    gradient = np.zeros((len(targets), 2, 2))
    plan = None
    far_counts = {}
    # A single constant reference displacement cancels in the closed-boundary
    # representation. Keep it identical on the near and far paths.
    reference = np.mean(u, axis=0) if backend == "fmm" else np.zeros(2)
    if backend == "fmm":
        bounds = np.sort(panels[:, [0, -1]], axis=1)
        plan = SourceTargetPlan(points, origin + panels[:, [0, -1]].mean(axis=1),
                                origin + bounds, leaf=8, theta=theta)
        engines = [SourceFMM(plan, material, p=p, mode="gradient"),
                   *[_DoubleLayerGradient(plan, material, axis, p=p) for axis in range(2)]]
        abscissa, weights = local.regular_rule(max(12, p + 2))
        shape = local.shape(abscissa)
        for channel, engine in enumerate(engines):
            moments = {}
            for leaf in plan.source_leaves:
                value = np.zeros((engine.q, 1, 2))
                for panel in leaf.ids:
                    y, j, n = local.geometry(panel, abscissa)
                    basis = engine.cheb.basis(y + (origin - plan.origin), leaf.center, leaf.half)
                    data = shape @ panels_t[panel] if channel == 0 else (
                        (shape @ panels_u[panel] - reference) * n[:, channel - 1, None])
                    value[:, 0, :] += basis.T @ ((weights * j)[:, None] * data)
                moments[leaf.number] = value
            gradient += engine.far(moments)[:, 0].reshape(-1, 2, 2)
        gravity = GravityFMM(mesh, material, points, p=p, leaf=8, theta=theta)
        gradient += gravity.evaluate()[1]
        far_counts = {**plan.stats(), "gravity_M2L": gravity.report.get("last_counts", {}).get("M2L", 0)}
    groups = [(np.arange(len(targets)), np.arange(local.ne))] if plan is None else [
        (target.ids, source.ids) for target, source in plan.near]
    tolerance = 1e-3 / local.ne
    last_error = np.zeros(len(targets))
    unconverged = set()
    orders = [(n, local.regular_rule(n)) for n in (8, 12, 20, 32, 48, 72, 112)]
    for ids, sources in groups:
        for panel in sources:
            for chunk in np.array_split(ids, max(1, (len(ids) + 255) // 256)):
                # Reject evaluation on a panel even when no Gauss node is coincident.
                rel = targets[chunk] - panels[panel, 0]
                param = np.clip(rel @ delta[panel] / (delta[panel] @ delta[panel]), 0, 1)
                distances = np.linalg.norm(rel - param[:, None] * delta[panel], axis=1)
                if np.any(distances <= 1e-10 * local.element_length[panel]):
                    raise ValueError("Interior stress is undefined on the interface or exterior.")
                remaining = chunk.copy()
                previous = np.zeros((len(chunk), 3, 3))
                consecutive = np.zeros(len(chunk), dtype=int)
                for level, (_, rule) in enumerate(orders):
                    value = _integrate(local, material, panel, targets[remaining],
                                       panels_u[panel], panels_t[panel], *rule, plan is None,
                                       np.broadcast_to(reference, (len(remaining), 2)))
                    stress = _to_stress(material, value)
                    error = np.max(abs(stress - previous), axis=(1, 2))
                    consecutive = np.where((level > 0) & (error <= tolerance), consecutive + 1, 0)
                    good = consecutive >= 2
                    gradient[remaining[good]] += value[good]
                    last_error[remaining[good]] += error[good]
                    remaining, previous, consecutive = remaining[~good], stress[~good], consecutive[~good]
                    if not len(remaining):
                        break
                for i in remaining:
                    consecutive_de = 0
                    previous_de = None
                    for level in range(7):
                        rule = local.integration_rule(panel, targets[i], method="de", level=level)
                        trial = _integrate(local, material, panel, targets[i:i + 1],
                                           panels_u[panel], panels_t[panel], *rule, plan is None,
                                           reference[None, :])[0]
                        stress = _to_stress(material, trial)
                        if previous_de is not None:
                            error = float(np.max(abs(stress - previous_de)))
                            consecutive_de = consecutive_de + 1 if error <= tolerance else 0
                            if consecutive_de >= 2:
                                break
                        previous_de = stress
                    else:
                        unconverged.add(int(i))
                    gradient[i] += trial
                    last_error[i] += error
    return _to_stress(material, gradient), dict(
        backend=backend, quadrature_converged=not unconverged, unconverged_targets=sorted(unconverged),
        max_panel_sum_last_change_kPa=float(last_error.max()), stress_tolerance_kPa=1e-3,
        fmm_error_certified=False if plan is not None else None, **far_counts)
