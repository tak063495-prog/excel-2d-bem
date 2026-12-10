"""Fixed-cut strength continuation with explicit unresolved trials."""
from dataclasses import dataclass

import numpy as np

from ..gravity import measure


def force_balance(problem, result, order=32):
    """Region and whole-model force residuals; ``order`` is the per-panel Gauss order (default 32)."""
    records = []
    net_force = np.zeros(2)
    net_scale = 0.
    for region, traction in zip(problem.regions, result.traction):
        mesh = region["mesh"]
        point, weight = mesh.regular_rule(order)
        basis = mesh.shape(point)
        boundary = np.zeros(2)
        boundary_scale = 0.
        for index, nodal in enumerate(traction.reshape(-1, mesh.nfield, 2)):
            _, jac, _ = mesh.geometry(index, point)
            evaluated = basis @ nodal
            boundary += (weight * jac) @ evaluated
            boundary_scale += (weight * jac) @ np.linalg.norm(evaluated, axis=1)
        body = measure(mesh) * region["mat"].body_force
        if 'body_patches' in region:
            from ..body_patches import resultant
            body=resultant(region)[:2]
        scale = np.linalg.norm(body) + boundary_scale
        net_force += boundary + body
        net_scale += scale
        records.append(dict(region=region["name"], boundary_force=boundary, body_force=body,
                            residual_force=boundary + body, normalization_kN_m=scale,
                            relative_error=float(np.linalg.norm(boundary + body) / max(scale, 1e-12))))
    records.append(dict(region="whole_model", residual_force=net_force, normalization_kN_m=net_scale,
                        relative_error=float(np.linalg.norm(net_force) / max(net_scale, 1e-12))))
    return records


@dataclass
class StrengthTrial:
    factor: float
    result: object
    force: list
    accepted: bool

    def diagnostics(self):
        return dict(factor=self.factor, accepted=self.accepted, contact=self.result.report,
                    sliding_nodes=int(np.count_nonzero(self.result.sliding)),
                    peak_abs_jump_m=float(np.max(abs(self.result.jump))),
                    min_compression_kPa=float(np.min(self.result.compression)),
                    jump_m=self.result.jump, shear_kPa=self.result.shear,
                    compression_kPa=self.result.compression, capacity_kPa=self.result.capacity, force=self.force)


def continue_strength(problem, law, factors, *, pore_pressure=0):
    """Follow accepted slip increments; stop at the first unqualified trial."""
    factors = np.asarray(factors, dtype=float)
    if (factors.ndim != 1 or not len(factors) or not np.isfinite(factors).all()
            or factors[0] <= 0 or np.any(np.diff(factors) <= 0)):
        raise ValueError("Provide strictly increasing, positive strength factors.")
    history = []
    previous = None
    for factor in factors:
        result = problem.solve(law.reduced(factor), previous_jump=previous, pore_pressure=pore_pressure)
        force = force_balance(problem, result)
        accepted = result.report["converged"] and max(row["relative_error"] for row in force) <= 1e-7
        history.append(StrengthTrial(float(factor), result, force, accepted))
        if not accepted:
            break
        previous = result.jump.copy()
    return history
