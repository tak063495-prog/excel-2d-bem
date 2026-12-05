"""Re-evaluate candidate paths in the stress field of a contact trial."""
import numpy as np

from .contact import ClosedInterface
from .srm import force_balance
from .stress import interior_stress


def recover_cut_stress(points, line, surface, problem, result, *, guard, backend="direct",
                       evaluator=interior_stress):
    """Evaluate on the owning side; average two offset values near the cut.

    The diagnostic guard is a vertical sampling offset, reduced near the
    exterior. The average is a search convention, not an interface stress
    continuity condition. Interface equilibrium uses the original tractions.
    """
    points, line, surface = map(np.asarray, (points, line, surface))
    if not np.isfinite(guard) or guard <= 0:
        raise ValueError("Positive interface sampling guard required.")
    cut_height = np.interp(points[:, 0], line[:, 0], line[:, 1])
    surface_height = np.interp(points[:, 0], surface[:, 0], surface[:, 1])
    within = (points[:, 0] > line[0, 0]) & (points[:, 0] < line[-1, 0])
    above = within & (points[:, 1] > cut_height)
    offset = np.minimum(guard, (surface_height - cut_height) / 4)
    near = within & (abs(points[:, 1] - cut_height) <= offset)
    stress = np.zeros((len(points), 3, 3))
    checks = []
    for side, owns in enumerate((above, ~above)):
        indices = np.flatnonzero((owns & ~near) | near)
        if not len(indices):
            continue
        targets = points[indices].copy()
        near_ids = near[indices]
        targets[near_ids, 1] = cut_height[indices[near_ids]] + (1 - 2 * side) * offset[indices[near_ids]]
        region = problem.regions[side]
        values, check = evaluator(targets, region["mesh"], region["mat"],
                                  result.displacement[side], result.traction[side],
                                  backend=backend, check_inside=False)
        stress[indices] += values * np.where(near_ids, .5, 1)[:, None, None]
        checks.append(dict(side=region["name"], **check))
    return stress, dict(offset_m=guard, offset_sample_count=int(np.count_nonzero(near)),
                        quadrature_converged=all(check["quadrature_converged"] for check in checks),
                        subregions=checks)


def iterate_surface(graph, starting_nodes, ground, build_model, law, factor, *,
                    guard, max_iterations=5, exploratory=False, backend="direct",
                    evaluator=interior_stress):
    """Alternate fresh contact trials and path searches at fixed strength.

    No slip history is carried between incompatible cuts. Exploratory mode can
    inspect fields that fail the independent force gate while preserving their
    unresolved status. A rejected contact solve never supplies a new path.
    """
    if not isinstance(max_iterations, int) or max_iterations < 1:
        raise ValueError("A positive integer iteration cap is required.")
    reduced = law.reduced(factor)
    nodes = tuple(starting_nodes)
    visited = {nodes}
    points, inverse = np.unique(graph.samples.reshape(-1, 2), axis=0, return_inverse=True)
    history = []
    for index in range(max_iterations):
        line = graph.points[list(nodes)]
        problem = ClosedInterface(build_model(line))
        result = problem.solve(reduced)
        force = force_balance(problem, result)
        force_pass = max(row["relative_error"] for row in force) <= 1e-7
        row = dict(step=index + 1, line_m=line, contact=result.report, force=force,
                   force_pass=force_pass, sliding_nodes=int(np.count_nonzero(result.sliding)),
                   max_slip_m=float(np.max(abs(result.jump))))
        history.append(row)
        if not result.report["converged"]:
            return "UNRESOLVED_CONTACT", history
        if not force_pass and not exploratory:
            return "UNRESOLVED_FORCE_BALANCE", history
        values, checks = recover_cut_stress(points, line, ground, problem, result,
                                            guard=guard, backend=backend, evaluator=evaluator)
        row["stress"] = checks
        if not checks["quadrature_converged"]:
            return "UNRESOLVED_STRESS_QUADRATURE", history
        sampled = values[inverse, :2, :2].reshape(*graph.samples.shape[:2], 2, 2)
        try:
            search = graph.minimize(sampled, law.cohesion, law.friction)
        except ValueError as error:
            row["search_error"] = str(error)
            return "UNRESOLVED_SEARCH", history
        row["new_ratio"] = search.ratio
        row["new_line_m"] = graph.points[list(search.nodes)]
        if search.nodes == nodes:
            certified = all(step["force_pass"] for step in history)
            return "FIXED_POINT" if certified else "DIAGNOSTIC_FIXED_POINT", history
        if search.nodes in visited:
            return "PATH_CYCLE", history
        nodes = search.nodes
        visited.add(nodes)
    return "ITERATION_CAP", history
