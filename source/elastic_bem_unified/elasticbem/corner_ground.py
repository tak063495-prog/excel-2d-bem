"""Additional controls at a convex free/restrained boundary junction."""
import numpy as np

from .integral_ground import IntegralGround
from .quadratic_ground import QuadraticConvergenceError


def source_penalty_matrix(triangles):
    """Measure coefficient magnitude and jumps on matching P2 edges.

    Bernstein edge traces consist of two endpoint coefficients and one
    shared-edge coefficient. Compare them in the same physical direction.
    Compress I and the edge differences to one square-root factor.
    """
    pending = {}
    gram = np.eye(6*len(triangles))
    for cell, tri in enumerate(triangles):
        for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
            if tuple(tri[a]) > tuple(tri[b]):
                a, b = b, a
            edge = tuple(tri[a]), tuple(tri[b])
            current = 6*cell+np.array([a, mid, b])
            if edge not in pending:
                pending[edge] = current
                continue
            other = pending.pop(edge)
            gram[current, current] += 1.
            gram[other, other] += 1.
            gram[current, other] -= 1.
            gram[other, current] -= 1.
    return np.kron(np.linalg.cholesky(gram).T, np.eye(2))


class CornerGround(IntegralGround):
    """Keep the mixed endpoint gap in prediction and audit separate interior rays."""

    def __init__(self, model, corner, *, joint_controls=False, vertex_controls=False, source_penalty=0.):
        self.corner = np.asarray(corner, float)
        self.joint_controls = joint_controls
        self.vertex_controls = vertex_controls
        if not np.isfinite(source_penalty) or source_penalty < 0:
            raise ValueError("Require a finite nonnegative source penalty")
        super().__init__(model)
        self.source_regularizer = (source_penalty*source_penalty_matrix(self.vertices)
                                   if source_penalty else None)

    def evaluate(self, x, sine, parent, weight):
        residual, jac = super().evaluate(x, sine, parent, weight)
        if not weight or self.source_regularizer is None:
            return residual, jac
        # No regularization during final correction or independent replay.
        block = weight*self.source_regularizer
        return np.r_[residual, block@x], np.vstack((jac, block))

    def solve_coefficients(self, sine, parent):
        """Retry only a stalled prediction, from the identical committed history."""
        try:
            return super().solve_coefficients(sine, parent)
        except QuadraticConvergenceError as stalled:
            # Strong endpoint regularization can lead into a stalled active set.
            # Skip that predictor once, keeping the full unweighted equations.
            x, counts = self._solve(sine, parent, parent.coefficients.copy(),
                                    schedule=((.001, 65), (0., 360)))
            return x, stalled.iterations+counts

    def _interior(self, points):
        # Automatically generated probes have no assigned side at a cell edge.
        # Never apply this filter to retained peaks or user-supplied coordinates.
        v = self.vertices
        jac = (v[:, 1:]-v[:, :1]).transpose(0, 2, 1)
        rhs = (np.asarray(points)-v[:, :1]).transpose(0, 2, 1)
        a, b = np.linalg.solve(jac, rhs).transpose(1, 0, 2)
        inside = np.minimum(np.minimum(a, b), 1-a-b) > 1e-8
        return np.asarray(points)[inside.sum(axis=0) == 1]

    def _vertex_sites(self, mesh):
        """Approach internal vertices from each incident cell, never on an edge."""
        # An endpoint test alone would mistake a point partway along a panel
        # for an interior vertex, especially after free-surface redistribution.
        a, b = mesh.vertices[mesh.elements[:, [0, -1]]].transpose(1, 0, 2)
        edge = b-a
        length2 = np.sum(edge*edge, axis=1)
        sites = []
        for tri in self.vertices:
            for j, x in enumerate(tri):
                t = np.clip(np.sum((x-a)*edge, axis=1)/length2, 0., 1.)
                if np.min(np.linalg.norm((x-a)-t[:, None]*edge, axis=1)) <= 1e-10:
                    continue
                y, z = tri[(j+1) % 3], tri[(j+2) % 3]
                sites.extend((1-h)*x+h*((1-f)*y+f*z)
                             for h in (.0075, .02) for f in (.1, .5, .9))
        return np.asarray(sites).reshape(-1, 2)

    def extra_yield_sites(self):
        r = self.regions[0]
        mesh = r["mesh"]
        free = ~r["mask"].reshape(-1, 3, 2).any(axis=(1, 2))
        ends = mesh.elements[:, [0, -1]]
        ids = np.flatnonzero(np.linalg.norm(mesh.vertices-self.corner, axis=1) <= 1e-10)
        if len(ids) != 1:
            raise ValueError("Expected a unique boundary corner")
        incoming, = np.flatnonzero(ends[:, 1] == ids[0])
        outgoing, = np.flatnonzero(ends[:, 0] == ids[0])
        if free[incoming] == free[outgoing]:
            raise ValueError("Select a junction between a free and a restrained panel")
        self.junction = incoming, outgoing
        v = mesh.vertices[ids[0]]
        rays = mesh.vertices[[ends[outgoing, 1], ends[incoming, 0]]]-v
        start, stop = np.arctan2(rays[:, 1], rays[:, 0])
        angle = (stop-start) % (2*np.pi)
        if not 0 < angle < np.pi:
            raise ValueError("A convex counterclockwise corner is required")
        # Scale with the original domain span, independent of local mesh level.
        unit = np.ptp(mesh.vertices, axis=0).max()/4

        def fan(angles, radii):
            dirs = np.column_stack((np.cos(angles), np.sin(angles)))
            return self._interior(np.vstack([v+unit*d*dirs for d in radii]))

        angles = np.linspace(start, start+angle, 13)
        radii = (.007, .013, .024, .042, .078, .14)
        polar = fan(angles[1:-1], radii)
        monitor = fan((angles[1:]+angles[:-1])/2, (.009, .018, .032, .06, .12))
        # The projected stress may jump across an internal edge. A uniform
        # angular grid can miss a narrow peak on just one side of that edge.
        sides = []
        for tri in self.vertices:
            ids = np.flatnonzero(np.linalg.norm(tri-v, axis=1) <= 1e-10)
            if len(ids):
                d = np.roll(tri, -ids[0], axis=0)[1:]-v
                for theta in np.arctan2(d[:, 1], d[:, 0]):
                    offset = (theta-start) % (2*np.pi)
                    if .005 < offset < angle-.005:
                        sides.append(theta)
        directions = [t+delta for t in sorted(set(sides)) for delta in (-.003, .003)]
        near_edges = fan(directions, radii) if directions else np.empty((0, 2))
        skin, checks = [], []
        for a, b in ends[free]:
            x = mesh.vertices[a]
            e = mesh.vertices[b]-x
            inward = np.array([-e[1], e[0]])/np.linalg.norm(e)
            for depth in (.002, .006):
                skin.extend(x+t*e+unit*depth*inward for t in np.linspace(.035, .965, 13))
            checks.extend(x+t*e+unit*.0035*inward for t in np.linspace(.07, .93, 12))
        skin, checks = self._interior(skin), self._interior(checks)
        if min(len(polar), len(monitor), len(skin), len(checks)) == 0:
            raise ValueError("Insufficient interior sites for corner controls")
        # Resolve narrow bands along every triangle edge in barycentric
        # coordinates. The audit uses different depths and abscissae.
        def edge_strip(depths, fractions):
            sites = np.array([np.roll([h, (1-h)*t, (1-h)*(1-t)], i)
                              for h in depths for i in range(3) for t in fractions])
            return (sites@self.vertices).reshape(-1, 2)

        strip = edge_strip((.003, .009), np.linspace(.028, .972, 14))
        audit = edge_strip((.005, .0125), (.073, .171, .263, .367, .463, .563, .669, .767, .863, .957))
        self.monitors = dict(corner_rays=monitor.tolist(), free_surface=checks.tolist(),
                             cell_edges=audit.tolist())
        controls = [super().extra_yield_sites(), polar, skin, near_edges, strip]
        if self.joint_controls:
            # Bracket the displacement jump at each free joint on both sides.
            # The depths are independent of the number of boundary panels.
            following = {a: i for i, (a, b) in enumerate(ends)}
            extra = []
            for i, (a, b) in enumerate(ends):
                j = following[b]
                if not free[i] or not free[j]:
                    continue
                tangent = mesh.vertices[ends[j, 1]]-mesh.vertices[a]
                tangent /= np.linalg.norm(tangent)
                normal = np.array([-tangent[1], tangent[0]])
                extra.extend(mesh.vertices[b]+unit*h*(normal+t*tangent)
                             for h in (.0015, .004, .012) for t in (-.8, -.25, 0., .25, .8))
            if extra:
                controls.append(self._interior(extra))
        if self.vertex_controls:
            controls.append(self._vertex_sites(mesh))
        return np.vstack(controls)

    def corner_gap(self, z):
        i, j = self.junction
        u = self.decode(z*self.length)[0][0].reshape(-1, 3, 2)
        values = self.regions[0]["mesh"].shape(np.array([[-1.], [1.]])) @ u
        return values[i, 1]-values[j, 0]

    def jump(self, z):
        return np.r_[super().jump(z), self.corner_gap(z)]
