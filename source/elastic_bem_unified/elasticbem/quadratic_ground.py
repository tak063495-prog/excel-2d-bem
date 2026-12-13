"""Experimental P2 initial-stress BEM for dry, frictional plane strain.

The additional degrees of freedom describe deviatoric in-plane eigenstress.
The centre update is an equality; other sites regularize the interpolation
and impose yield inequalities. This is a spatial trial, never an Fs estimate.
"""
import copy
from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve

from .constitutive_mc import integrate
from .elastoplastic import _elastic_strain
from .interior_maps import BoundaryStrainMap
from .plastic_integrals import source_displacement, source_fields
from .prescribed_plastic import PrescribedPlasticProblem
from .quadratic_triangle import basis, polynomial, potentials


DIRECTIONS = np.array([np.diag([1., -1., 0.]), [[0., 1., 0.], [1., 0., 0.], [0., 0., 0.]]])
LIMIT = .05


class QuadraticConvergenceError(RuntimeError):
    """The coefficient solve stalled before any material state was committed."""

    def __init__(self, iterations):
        super().__init__("Unresolved quadratic centre equations or yield inequalities")
        self.iterations = iterations


def lattice(order):
    """Interior triangular grid. The centroid is kept separate."""
    return np.array([(i+.25, j+.25, order-i-j+.25)
                     for i in range(order+1) for j in range(order-i+1)
                     if not i == j == order-i-j])/(order+.75)


def fitting_sites():
    rim = [np.roll([.015, .015+j*.955/10, .97-j*.955/10], i)
           for offset in (0., .5) for i in range(3) for j in np.arange(10)+offset]
    return np.vstack(([1/3]*3, lattice(8), rim))


def audit_sites():
    fractions = (.4, .75, .1, .2, .3, .5, .6, .7, .8, .9)
    return np.vstack([f*np.eye(3)+(1-f)/3 for f in fractions]+[lattice(11)])


def _components(stress):
    return np.stack((-.5*(stress[:, 0, 0]+stress[:, 1, 1]),
                     .5*(stress[:, 0, 0]-stress[:, 1, 1]), stress[:, 0, 1]), axis=1)


def _tensor(components, nu):
    p, d, shear = components.T
    s = np.zeros((len(p), 3, 3))
    s[:, 0, 0], s[:, 1, 1], s[:, 2, 2] = d-p, -d-p, -2*nu*p
    s[:, 0, 1] = s[:, 1, 0] = shear
    return s


@dataclass(frozen=True)
class Field:
    """One full-gravity field. Never interchangeable with a P0 restart."""
    boundary_unknown: np.ndarray
    plastic_states: tuple
    coefficients: np.ndarray
    factor: float = 2.


class QuadraticGround(PrescribedPlasticProblem):
    """Use the original BEM boundary operator, gravity, supports and force checks."""

    def extra_yield_sites(self):
        return np.empty((0, 2))

    def __init__(self, model):
        regions = model["regions"]
        if len(regions) != 1 or model.get("interfaces") or not model.get("equilibrium_compatibility"):
            raise ValueError("A single equilibrated region without interfaces is required")
        region = regions[0]
        m = region["material"]
        cells = region["plastic_support"]
        if (not 1 <= len(cells) <= 32 or any(len(c["vertices"]) != 3 for c in cells)
                or m["c"] != 0 or m.get("psi_deg", 0) != 0 or not m.get("zero_psi_tension_apex")
                or m.get("tensile_strength") is not None or not 0 < m["nu"] < .5
                or not 0 < m["phi_deg"] < 90
                or np.sin(np.radians(m["phi_deg"])) <= 1-2*m["nu"]):
            raise ValueError("Require 1..32 triangles, c=psi=0 and sin(phi)>1-2*nu")
        if (len(region["body_patches"]) != 1 or region["body_patches"][0]["gamma_total"] <= 0
                or any(region["body_patches"][0]["pressure"])
                or any(any(b["values"]) for b in region["boundary_conditions"])
                or model.get("element_order") != 2):
            raise ValueError("Only dry gravity and homogeneous quadratic boundary data supported")
        super().__init__(model)
        if (not self.bindings[0][2].composite_apex or np.any(self.b_surface)
                or np.any(self.water_t[0]) or np.any(self.surface_u[0])):
            raise ValueError("Non-proportional or unsupported loading")
        self.vertices = np.array([cell.vertices for _, cell, _ in self.bindings])
        self.mat = self.regions[0]["mat"]
        self.guards = self.extra_yield_sites()
        # Dense strain maps and the audit tensors scale with both partitions.
        self.map_budget = model.get("solver", {}).get("memory_mb", 4096)*1024**2
        self.check_map_budget(0)

    def check_map_budget(self, additional):
        rows = max(len(fitting_sites())*self.m+len(self.guards), len(audit_sites())*self.m+additional)
        size = 8*(self.n**2*8+rows*
                  (8*self.n+24*12*self.m))
        if size > self.map_budget:
            raise ValueError("Quadratic maps exceed the model memory budget")

    def sources(self, state, k):
        if not isinstance(state, Field):
            return super().sources(state, k)
        if k != 0:
            raise ValueError("Unexpected region")
        coeff = state.coefficients.reshape(self.m, 6, 2)
        return [(cell, polynomial(cell, np.einsum("kd,dij->kij", v, DIRECTIONS)))
                for (_, cell, _), v in zip(self.bindings, coeff, strict=True)]

    def _certify_source_displacement(self, points, cell, P, mat):
        # Independent adaptive surface rule. Do not reuse the closed moments.
        return source_displacement(points, cell, P, mat, rtol=1e-12, atol=1e-14, max_level=8)[0]

    def _certify_source_stress(self, points, cell, P, mat):
        return source_fields(points, cell, P, mat, rtol=1e-12, u_atol=1e-14,
                             stress_atol=1e-10, max_level=8).stress

    def jump(self, z):
        """Endpoint mismatch between adjacent all-traction quadratic panels."""
        r = self.regions[0]
        mesh = r["mesh"]
        free = ~r["mask"].reshape(-1, 3, 2).any(axis=(1, 2))
        ends = mesh.elements[:, [0, -1]]
        starts = {int(a): i for i, (a, _) in enumerate(ends)}
        following = np.array([starts[int(b)] for _, b in ends])
        ids = np.flatnonzero(free & free[following])
        u = self.decode(z*self.length)[0][0].reshape(-1, 3, 2)
        values = mesh.shape(np.array([[-1.], [1.]])) @ u
        return (values[ids, 1]-values[following[ids], 0]).ravel()

    def assemble_quadratic(self):
        sites = fitting_sites()
        points = np.vstack(((sites@self.vertices).reshape(-1, 2), self.guards))
        r = self.regions[0]
        mesh = copy.copy(r["mesh"])
        mesh.requires_body_patch_sources = False
        cols = self.m*12
        q = np.zeros((self.n, cols))
        B = np.zeros((len(points), 3, cols))
        X = np.zeros((len(points), 2, cols))
        for i, (_, cell, _) in enumerate(self.bindings):
            sl = slice(12*i, 12*(i+1))
            disp = potentials(mesh.x, cell, self.mat, DIRECTIONS, displacement_only=True)
            q[:, sl] = disp.reshape(self.n, 12)/self.length
            B[:, :, sl] = _components(potentials(points, cell, self.mat, DIRECTIONS)[1])
            rows = slice(i*len(sites), (i+1)*len(sites))
            X[rows, :, sl] = np.kron(basis(sites), np.eye(2)).reshape(-1, 2, 12)
        rigid = r["equilibrium"]["q"]
        q -= rigid@(rigid.T@q)
        self.response = self.elastic_inverse(q, 1e-13)
        trace = BoundaryStrainMap(points, mesh, self.mat, self.length, self.mat.E,
                                  stress_tol=1e-6, max_levels=9, high_precision_fallback=True)

        def boundary(z):
            u, t = self.decode(z*self.length)
            strain = trace.apply(u[0], t[0]).reshape(-1, 3)
            return np.column_stack((-(self.mat.mu+self.mat.lam)*(strain[:, 0]+strain[:, 1]),
                                   self.mat.mu*(strain[:, 0]-strain[:, 1]), 2*self.mat.mu*strain[:, 2]))

        self.elastic = boundary(self.zb)+_components(self._body(0, points)[1])
        for i in range(cols):
            B[:, :, i] += boundary(self.response[:, i])
        self.stress_map, self.eigen_map = B, X
        self.centres = np.zeros(len(points), bool)
        self.centres[:self.m*len(sites):len(sites)] = True
        self.gap = self.jump(self.zb)
        self.gap_map = np.column_stack([self.jump(z) for z in self.response.T])

    def evaluate(self, x, sine, parent, weight):
        """Semismooth residual and derivative for a full-load strength trial."""
        B, X = self.stress_map, self.eigen_map
        stress = self.elastic+B@x
        p, d = stress[:, 0], stress[:, 1:]
        q = np.linalg.norm(d, axis=1)
        increment = X@(x-parent)
        trial = d+increment
        radius = np.maximum(np.linalg.norm(trial, axis=1), 1e-12)
        ratio = sine*p/radius
        direction = trial/radius[:, None]
        # The in-plane zero-dilation radial return is valid on the smooth face.
        # A fresh 3D MC update at every centre is mandatory before acceptance.
        flow = increment-trial*np.maximum(1-ratio, 0)[:, None]
        dt = B[:, 1:]+X
        projection = np.einsum("ij,ijk->ik", direction, dt)
        jac = X-np.where((ratio < 1)[:, None, None],
                         (1-ratio)[:, None, None]*dt+direction[:, :, None]*
                         (ratio[:, None]*projection-sine*B[:, 0])[:, None], 0.)
        # Two times (q - sin(phi)*p) is the MC function. Reserve headroom
        # between the 2.4% fitting ceiling and the independent 5% audit.
        scale = 2+4*self.mat.nu**2
        norm = np.sqrt(scale*p**2+2*(d*d).sum(axis=1))
        dn = (scale*p[:, None]*B[:, 0]+2*np.einsum("ij,ijk->ik", d, B[:, 1:]))/np.maximum(norm, 1)[:, None]
        excess = q-sine*p-.012*np.maximum(norm, 1.)
        dexcess = ((d/np.maximum(q, 1e-14)[:, None])[:, None, :]@B[:, 1:])[:, 0]-sine*B[:, 0]
        dexcess -= .012*dn*(norm > 1)[:, None]
        c = self.centres
        active = (excess > 0) & ~c
        values = [2*flow[c].ravel(), excess[active]]
        blocks = [2*jac[c].reshape(-1, len(x)), dexcess[active]]
        if weight:
            # Penalize endpoint gaps during prediction only, in stress units.
            penalty = 1000*self.mat.E
            values += [weight*flow[~c].ravel(), weight*.03*(x-parent),
                       weight*penalty*(self.gap+self.gap_map@x)]
            blocks += [weight*jac[~c].reshape(-1, len(x)), weight*.03*np.eye(len(x)),
                       weight*penalty*self.gap_map]
        return np.concatenate(values), np.vstack(blocks)

    def solve_coefficients(self, sine, parent):
        return self._solve(sine, parent, parent.copy())

    def _solve(self, sine, parent, x, *, schedule=((.03, 50), (.001, 65), (0., 360))):
        iterations = []
        for weight, limit in schedule:
            residual, jac = self.evaluate(x, sine, parent, weight)
            damping = 1e-5
            count = 0
            while count < limit and np.max(abs(residual)) >= 2e-11:
                count += 1
                normal = jac.T@jac
                rhs = -(jac.T@residual)
                for _ in range(14):
                    dx = solve(normal+damping*np.eye(len(x)), rhs, assume_a="pos")
                    trial, tangent = self.evaluate(x+dx, sine, parent, weight)
                    if trial@trial < residual@residual:
                        x, residual, jac = x+dx, trial, tangent
                        damping = max(damping*.25, 1e-13)
                        break
                    damping *= 6
                else:
                    break
            iterations.append(count)
        if not np.isfinite(x).all() or not np.max(abs(residual)) < 2e-11:
            raise QuadraticConvergenceError(iterations)
        return x, iterations

    def check_centres(self, x, parameters, history, loads):
        """Verify each proportional gravity increment, and each subsequent Fs.

        With c=psi=0 and no surcharge, at fixed strength the first proportional
        solution scales with gravity. Replay every requested step against its
        actual parent using the full spectral algorithm, including all corners.
        """
        stress = _tensor((self.elastic+self.stress_map@x)[self.centres], self.mat.nu)
        eigen = np.einsum("pd,dij->pij", (self.eigen_map@x)[self.centres], DIRECTIONS)
        strain = _elastic_strain(stress+eigen, self.mat)
        records = []
        for factor in loads:
            gravity, _ = self.components(factor)
            updated = []
            for eps, previous in zip(strain, history, strict=True):
                local = integrate(gravity*eps[:2, :2], parameters, previous,
                                  state="plane_strain", need_tangent=False)
                updated.append(local.state)
            error = max(np.linalg.norm(a.stress-gravity*b)/max(1., np.linalg.norm(gravity*b))
                        for a, b in zip(updated, stress, strict=True))
            if not np.isfinite(error) or error > 1e-8:
                raise ValueError("Full Mohr-Coulomb centre replay disagrees with the fitted field")
            records.append(dict(factor=factor, relative_stress_error=error))
            history = tuple(updated)
        field = Field(self.zb+self.response@x, history, x.copy())
        return field, records

    def physical_checks(self, field, parameters):
        # The final input model contains the weakest strength. Use the actual
        # strength of this stage for the unmodified prescribed-field checks.
        view = copy.copy(self)
        view.bindings = [(k, cell, parameters) for k, cell, _ in self.bindings]
        checks = view.certify(field)
        checks["independent_P2_sample_checks"] = self.m*(self.m+self.n//2)
        gates = [checks[k] for k in ("boundary_residual", "constitutive_stress_residual",
                                    "local_state_residual", "relative_force_imbalance")]
        if not np.isfinite(gates).all() or max(gates[:3]) > 1e-8 or gates[3] > 1e-7:
            raise RuntimeError("Quadratic boundary, constitutive or equilibrium verification failed")
        return checks

    def check_points(self, retained):
        """Build a disjoint audit set. Earlier peak sites remain mandatory."""
        self.check_map_budget(len(retained))
        bary = audit_sites()
        sites = (bary@self.vertices).reshape(-1, 2)
        owners = np.repeat(np.arange(self.m), len(bary))
        local = np.tile(bary, (self.m, 1))
        if len(retained):
            points = np.asarray(retained, float)
            if points.shape != (len(retained), 2) or not np.isfinite(points).all():
                raise ValueError("Invalid retained point")
            jac = (self.vertices[:, 1:]-self.vertices[:, :1]).transpose(0, 2, 1)
            rhs = (points-self.vertices[:, :1]).transpose(0, 2, 1)
            a, b = np.linalg.solve(jac, rhs).transpose(1, 0, 2)
            inside = np.minimum(np.minimum(a, b), 1-a-b) > 1e-10
            invalid = np.flatnonzero(inside.sum(axis=0) != 1)
            if len(invalid):
                point = points[invalid[0]]
                raise ValueError(f"Retained peak must lie strictly inside one cell: {point.tolist()}")
            ids = inside.argmax(axis=0)
            u, v = a[ids, np.arange(len(points))], b[ids, np.arange(len(points))]
            sites = np.vstack((sites, points))
            owners = np.r_[owners, ids]
            local = np.vstack((local, np.column_stack((1-u-v, u, v))))
        return sites, owners, local

    def audit_maps(self, retained):
        sites, owners, local = self.check_points(retained)
        mesh = copy.copy(self.regions[0]["mesh"])
        mesh.requires_body_patch_sources = False
        trace = BoundaryStrainMap(sites, mesh, self.mat, self.length, self.mat.E,
                                  stress_tol=1e-7, max_levels=9, high_precision_fallback=True)
        known = self._body(0, sites)[1]
        sources = [potentials(sites, cell, self.mat, DIRECTIONS)[1] for _, cell, _ in self.bindings]
        return sites, owners, local, trace, known, sources

    def audit(self, field, parameters, maps, previous):
        sites, owners, local, trace, known, sources = maps
        uu, tt = self.boundary_fields(field)
        strain = trace.apply(uu[0], tt[0]).reshape(-1, 3)
        eps = strain[:, [0, 2, 2, 1]].reshape(-1, 2, 2)
        stress = self.mat.stress(eps)+known
        coeff = field.coefficients.reshape(self.m, 12)
        for source, row in zip(sources, coeff, strict=True):
            stress += source@row
        if not np.isfinite(stress).all():
            raise ValueError("Invalid off-centre stress")
        principal = np.linalg.eigvalsh(stress)[:, ::-1]
        yield_value = np.maximum(0., np.max(principal@parameters.yield_normals.T, axis=1))
        scale = np.maximum(1., np.linalg.norm(stress, axis=(1, 2)))
        excess = yield_value/scale
        # Independent local strain-driven history. Yield admissibility of the
        # reconstructed stress cannot by itself establish flow compatibility.
        ep = np.einsum("pi,pij,jkl->pkl", basis(local), coeff[owners].reshape(-1, 6, 2), DIRECTIONS)
        total = _elastic_strain(stress+ep, self.mat)
        replay = tuple(integrate(e[:2, :2], parameters, parent, state="plane_strain",
                                 need_tangent=False).state
                       for e, parent in zip(total, previous, strict=True))
        difference = np.linalg.norm(np.array([a.stress for a in replay])-stress, axis=(1, 2))
        if not np.isfinite(difference).all():
            raise ValueError("Invalid local flow replay")
        grid = excess[:self.m*len(audit_sites())].reshape(self.m, -1)
        i = int(np.argmax(excess))
        report = dict(samples=len(sites), retained_count=len(sites)-grid.size,
                      standard_maximum=float(grid[:, :6].max()), ray_maximum=float(grid[:, :30].max()),
                      lattice_maximum=float(grid[:, 30:].max()),
                      maximum_normalized_yield_excess=float(excess[i]), limit=LIMIT,
                      passed=bool(excess[i] <= LIMIT), worst=dict(point=sites[i].tolist(), cell=int(owners[i]),
                      effective_stress=stress[i].tolist(), yield_excess_kPa=float(yield_value[i])),
                      cell_maximum=grid.max(axis=1).tolist(), retained_excess=excess[grid.size:].tolist(),
                      maximum_flow_stress_difference_kPa=float(max(difference)),
                      maximum_normalized_flow_difference=float(max(difference/scale)))
        return report, replay, np.column_stack((owners, sites, stress[:, 0, 0], stress[:, 1, 1],
                                               stress[:, 2, 2], stress[:, 0, 1], excess, difference))
