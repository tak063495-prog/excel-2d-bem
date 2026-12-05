"""Spatial Biot increments with a constant Exact MC history on each support."""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import root
from .biot_material import BiotPoint, Drainage, strength_trial
from .seepage import solve_seepage
from .constitutive_mc import commit_trial, integrate, tensor, vector
from .hydro_bem import HydroState
from .plastic_support import PolynomialStress


@dataclass(frozen=True)
class HydroplasticState:
    hydro: HydroState
    points: tuple  # regional tuples of PlasticState, in hydraulic support order


@dataclass(frozen=True)
class HydroplasticIncrement:
    state: HydroplasticState
    coupled: object
    stress_residual: float


@dataclass(frozen=True)
class StrengthResponse:
    state: HydroState
    mechanics: object
    fluid: object
    local_mass_error: float | None


class HydroplasticBEM:
    def __init__(self, coupled, materials):
        self.coupled = coupled
        self.materials = tuple(materials)
        if len(self.materials) != len(coupled.regions):
            raise ValueError("One MC material per region required")
        for params, region in zip(self.materials, coupled.mechanics.actions.regions):
            mat = region["mat"]
            if (params.E, params.nu) != (mat.E, mat.nu) or (
                mat.dimension == 2 and mat.state != "plane_strain"
            ):
                raise ValueError(
                    "MC and BEM require matching isotropic elastic moduli and plane strain or 3D"
                )

    def strength_snapshot(self, state, factor):
        """Fork every pressure/strain DOF and material history at one accepted time."""
        if len(state.points) != len(self.materials):
            raise ValueError("One history group per region required")
        regions, materials = [], []
        for cells, points, material, p in zip(
            self.coupled.cells,
            state.points,
            self.materials,
            self.coupled._partition(np.asarray(state.hydro.pressure)),
        ):
            if len(cells) != len(points):
                raise ValueError("One material history per support required")
            copies = []
            for cell, point, values in zip(cells, points, p):
                pressure = cell.interpolate(values)(cell.cell.center[None])[0]
                clone, reduced = strength_trial(
                    BiotPoint(point, pressure), material, factor
                )
                copies.append(clone.mechanical)
            regions.append(tuple(copies))
            materials.append(reduced)
        if len(regions) != len(self.materials):
            raise ValueError("Incomplete regional histories")
        return HydroplasticBEM(self.coupled, materials), HydroplasticState(
            HydroState(tuple(state.hydro.pressure), tuple(state.hydro.volume_strain)),
            tuple(regions),
        )

    def advance(self, parent, sources, dt, *, reduced=True, max_evaluations=100):
        """Close prescribed eigenstress BEM and MC from the same accepted parent."""

        def response(stresses):
            return self.coupled.advance(
                parent.hydro,
                sources,
                dt,
                monolithic=not reduced,
                reduced=reduced,
                plastic=stresses,
            )

        return self._equilibrate(parent, response, max_evaluations)

    def strength_bracket(
        self, parent, drainage, lower, upper, classify, *, width=0.005, gauge_head=None
    ):
        """Bracket an explicitly classified limit, starting each factor at the same parent.

        The classifier receives the factor and its equilibrated spatial increment.
        It must return True (stable), False (unstable) or None (unresolved).
        Equilibrium failures propagate and never certify an unstable bound.
        """
        from .srm_reference import refine_stability_bracket

        def stability(factor):
            trial = self.strength_increment(
                parent, factor, drainage, gauge_head=gauge_head
            )
            return classify(factor, trial)

        return refine_stability_bracket(stability, lower, upper, width)

    def strength_increment(
        self, parent, factor, drainage, *, gauge_head=None, max_evaluations=100
    ):
        """Equilibrate a strength trial at a copied physical time without advancing that clock."""
        if not isinstance(drainage, Drainage):
            raise ValueError("Specify an explicit drainage mode")
        branch, start = self.strength_snapshot(parent, factor)
        model = self.coupled
        old_p = np.asarray(start.hydro.pressure)
        old_e = np.asarray(start.hydro.volume_strain)
        fixed_p = old_p
        flow = None
        if drainage is Drainage.DRAINED:
            # A pure-Neumann component has no prescribed absolute equilibrium pressure.
            neighbors = [set() for _ in model.regions]
            for link in model.interfaces:
                i, j = link.first[0], link.second[0]
                neighbors[i].add(j)
                neighbors[j].add(i)
            remaining = set(range(len(neighbors)))
            while remaining:
                component = [remaining.pop()]
                for i in component:
                    new = neighbors[i] & remaining
                    component.extend(new)
                    remaining -= new
                if gauge_head is None and not any(
                    kind in ("pressure", "head")
                    for i in component
                    for kind, _ in model.regions[i].boundary.values()
                ):
                    raise ValueError(
                        "Specify the equilibrated head datum for a closed drained component"
                    )
            flow = solve_seepage(
                model.regions,
                model.interfaces,
                gamma_w=model.gamma_w,
                vertical=model.vertical,
                gauge_head=0.0 if gauge_head is None else gauge_head,
                backend=model.hydraulic_backend,
            )
            fixed_p = np.concatenate(
                [
                    cell.project(
                        lambda x, r=r: flow.evaluate(
                            r, x, backend=model.hydraulic_backend
                        )[1]
                    )
                    for r, cells in enumerate(model.cells)
                    for cell in cells
                ]
            )
        elif gauge_head is not None:
            raise ValueError("A head datum applies only to drained equilibrium")
        if drainage is Drainage.UNDRAINED:
            if np.any(model.storage <= 0):
                raise ValueError("Local undrained update requires positive storage")
            ratios = np.concatenate(
                [
                    np.full(
                        len(c) * (model.regions[i].mesh.dimension + 1),
                        model.alpha[i] / model.storage[i],
                    )
                    for i, c in enumerate(model.cells)
                ]
            )
            zero = np.zeros(model.n)
            base = model._mechanical(zero)[0]
            E = np.column_stack(
                [model._mechanical(v)[0] - base for v in np.eye(model.n)]
            )
            matrix = np.eye(model.n) + ratios[:, None] * E

        def response(stresses):
            p = fixed_p
            if drainage is Drainage.UNDRAINED:
                intercept = model._mechanical(zero, stresses)[0]
                p = np.linalg.solve(matrix, old_p + ratios * (old_e - intercept))
            strain, mechanics = model._mechanical(p, stresses)
            error = None
            if drainage is Drainage.UNDRAINED:
                delta = ratios * (strain - old_e)
                error = float(
                    np.max(
                        abs(p - old_p + delta)
                        / np.maximum(1e-8, abs(p) + abs(old_p) + abs(delta))
                    )
                )
                if error > 1e-8:
                    raise RuntimeError(
                        "Undrained strength trial failed local fluid-content balance"
                    )
            return StrengthResponse(
                HydroState(tuple(p), tuple(strain)), mechanics, flow, error
            )

        return branch._equilibrate(start, response, max_evaluations)

    def _equilibrate(self, parent, response, max_evaluations):
        model = self.coupled
        if len(parent.points) != len(model.cells) or any(
            len(c) != len(h) for c, h in zip(model.cells, parent.points)
        ):
            raise ValueError("One accepted history per hydraulic support required")
        if max_evaluations < 1:
            raise ValueError("Positive evaluation budget required")
        d = model.regions[0].mesh.dimension
        ids = [0, 1, 2, 3] if d == 2 else list(range(6))
        seed = np.array(
            [
                vector(point.plastic_strain)[ids]
                for group in parent.points
                for point in group
            ]
        )
        evaluations = 0

        def evaluate(values):
            nonlocal evaluations
            if evaluations >= max_evaluations:
                raise RuntimeError(
                    "Rejected spatial MC/Biot increment: evaluation budget exhausted"
                )
            evaluations += 1
            stresses = []
            iterator = iter(values.reshape(seed.shape))
            for cells, mat in zip(model.cells, self.materials):
                group = []
                for cell in cells:
                    components = np.zeros(6)
                    components[ids] = next(iterator)
                    stress = mat.elastic.stress(tensor(components))
                    group.append(
                        (
                            cell.cell,
                            PolynomialStress(cell.cell.center, {(0,) * d: stress}),
                        )
                    )
                stresses.append(group)
            step = response(stresses)
            residuals, trials = [], []
            for r, (mat, cells, old) in enumerate(
                zip(self.materials, model.cells, parent.points)
            ):
                xyz = np.array([cell.cell.center for cell in cells])
                effective = step.mechanics.evaluate(r, xyz)[2]
                group = []
                for eff, point, (cell, poly) in zip(effective, old, stresses[r]):
                    elastic_stress = eff + poly.evaluate(cell.center[None])[0]
                    strain = (
                        (1 + mat.nu) * elastic_stress
                        - mat.nu * np.trace(elastic_stress) * np.eye(3)
                    ) / mat.E
                    trial = integrate(
                        strain[:d, :d],
                        mat,
                        point,
                        "plane_strain" if d == 2 else "three_dimensional",
                    )
                    group.append(trial)
                    residuals.extend(vector(eff - trial.state.stress)[ids] / mat.E)
                trials.append(group)
            return np.array(residuals), trials, step

        values = seed.ravel()
        residual, trials, step = evaluate(values)

        def relative(residual, trials):
            blocks = iter(residual.reshape(-1, len(ids)))
            return max(
                np.max(abs(next(blocks)))
                * material.E
                / max(1.0, np.linalg.norm(t.state.stress))
                for group, material in zip(trials, self.materials)
                for t in group
            )

        error = relative(residual, trials)
        if error > 1e-8:
            answer = root(
                lambda v: evaluate(v)[0],
                values,
                method="hybr",
                options=dict(maxfev=max_evaluations, xtol=1e-10, eps=1e-10),
            )
            residual, trials, step = evaluate(answer.x)
            error = relative(residual, trials)
        if not np.isfinite(error) or error > 1e-8:
            raise RuntimeError(
                f"Rejected spatial MC/Biot increment at stress residual {error:g}"
            )
        points = tuple(
            tuple(commit_trial(p, t) for p, t in zip(group, updates))
            for group, updates in zip(parent.points, trials)
        )
        return HydroplasticIncrement(HydroplasticState(step.state, points), step, error)
