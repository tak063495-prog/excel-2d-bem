"""Fixed-cut strength continuation with explicit unresolved trials."""
from dataclasses import dataclass

import numpy as np

from ..gravity import measure


def force_balance(problem, result):
    records = []
    for region, traction in zip(problem.regions, result.traction):
        mesh = region["mesh"]
        point, weight = mesh.regular_rule(8)
        basis = mesh.shape(point)
        panel_force = []
        for index, nodal in enumerate(traction.reshape(-1, mesh.nfield, 2)):
            _, jac, _ = mesh.geometry(index, point)
            panel_force.append((weight * jac) @ (basis @ nodal))
        boundary = np.sum(panel_force, axis=0)
        body = measure(mesh) * region["mat"].body_force
        scale = max(np.linalg.norm(body) + np.linalg.norm(panel_force, axis=1).sum(), 1.)
        records.append(dict(region=region["name"], boundary_force=boundary, body_force=body,
                            relative_error=float(np.linalg.norm(boundary + body) / scale)))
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
