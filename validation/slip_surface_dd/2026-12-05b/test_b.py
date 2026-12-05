"""Unit tests for the 2026-12-05b options (reach, band, graded panels, tolerances)."""
import unittest

import numpy as np

from elasticbem.slip_surface_dd.geometry import _side_parameters, cut_model, polygon_region, surface_graph

GROUND = [[0, 10], [10, 10], [16, 4], [20, 4]]


def original_edges(surface, spacing, starts, exits, floor=0, max_slope=2):
    """Verbatim 2026-12-05 edge rule (adjacent columns only)."""
    surface = np.asarray(surface, float)
    xmin, xmax = starts[0], exits[1]
    columns = np.linspace(xmin, xmax, int(np.ceil((xmax - xmin) / spacing)) + 1)
    ground = lambda x: np.interp(x, surface[:, 0], surface[:, 1])
    points, edges, first, last, previous = [], [], [], [], []
    for x in columns:
        top = float(ground(x))
        levels = list(np.arange(floor + spacing, top - spacing * .4, spacing))
        at_start, at_end = starts[0] <= x <= starts[1], exits[0] <= x <= exits[1]
        if at_start or at_end:
            levels.append(top)
            (first if at_start else last).append(len(points) + len(levels) - 1)
        current = []
        for y in levels:
            right = len(points)
            points.append((x, y))
            current.append(right)
            for left in previous:
                a, b = points[left]
                if abs(y - b) > max_slope * (x - a) or (left in first and right in last):
                    continue
                knots = surface[(a < surface[:, 0]) & (surface[:, 0] < x), 0]
                test = np.r_[knots, a + (x - a) * np.array([.1127, .5, .8873])]
                if np.all(b + (y - b) * (test - a) / (x - a) < ground(test) - 1e-9):
                    edges.append((left, right))
        previous = current
    return np.asarray(points), np.asarray(edges)


class ReachTests(unittest.TestCase):
    def test_reach_one_is_unchanged(self):
        graph = surface_graph(GROUND, 1., [2, 10], [12, 19])
        points, edges = original_edges(GROUND, 1., [2, 10], [12, 19])
        np.testing.assert_array_equal(graph.points, points)
        np.testing.assert_array_equal(graph.edges, edges)

    def test_reach_adds_intermediate_slopes(self):
        one = surface_graph(GROUND, 1., [2, 10], [12, 19])
        three = surface_graph(GROUND, 1., [2, 10], [12, 19], reach=3)
        self.assertTrue({tuple(e) for e in one.edges} <= {tuple(e) for e in three.edges})
        slopes = {round(abs(t[1] / t[0]), 6) for t in three.tangents}
        self.assertIn(round(1 / 3, 6), slopes)
        self.assertLessEqual(max(slopes), 2 + 1e-12)

    def test_band_keeps_vertices_near_line(self):
        line = np.array([[6., 10.], [10., 6.], [16., 4.]])
        graph = surface_graph(GROUND, .25, [2, 10], [12, 19], reach=4, band=(line, .5))
        interior = [i for i in range(len(graph.points)) if i not in graph.starts | graph.ends]
        y = np.interp(graph.points[interior, 0], line[:, 0], line[:, 1])
        self.assertTrue(np.all(abs(graph.points[interior, 1] - y) <= .5 + 1e-12))
        self.assertTrue(all(abs(graph.points[i, 0] - 6) <= .5 for i in graph.starts))

    def test_bad_reach_rejected(self):
        with self.assertRaises(ValueError):
            surface_graph(GROUND, 1., [2, 10], [12, 19], reach=0)


class CompositeTests(unittest.TestCase):
    def test_composite_rule_matches_single_rule_for_uniform_stress(self):
        plain = surface_graph(GROUND, 1., [2, 10], [12, 19], reach=2)
        comp = surface_graph(GROUND, 1., [2, 10], [12, 19], reach=2, sample_spacing=.3)
        self.assertEqual(comp.samples.shape[1], 1)
        np.testing.assert_allclose(np.bincount(comp.sample_edge, comp.weights[:, 0]), plain.lengths)
        stress = np.array([[-30., 12.], [12., -50.]])
        r1 = plain.minimize(np.broadcast_to(stress, plain.samples.shape[:2] + (2, 2)), 5, .3)
        r2 = comp.minimize(np.broadcast_to(stress, comp.samples.shape[:2] + (2, 2)), 5, .3)
        self.assertAlmostEqual(r1.ratio, r2.ratio, places=12)

    def test_composite_refines_near_corner(self):
        graph = surface_graph(GROUND, 1., [2, 10], [12, 19], reach=2, sample_spacing=1.)
        counts = np.bincount(graph.sample_edge) // 3
        near = np.array([np.min(np.linalg.norm(graph.samples[graph.sample_edge == e, 0] - [16, 4], axis=1))
                         for e in range(len(graph.edges))])
        self.assertGreater(counts[near < .5].mean(), counts[near > 3].mean())


class PanelTests(unittest.TestCase):
    def test_grading_is_direction_independent(self):
        a, b = np.array([0., 0.]), np.array([3., 1.])
        refine = ([[0, 0], [3, 1]], .05, .5)
        forward, backward = _side_parameters(a, b, 1., refine), _side_parameters(b, a, 1., refine)
        np.testing.assert_allclose(1 - backward[::-1], forward, atol=1e-14)
        self.assertLess(forward[1] * np.hypot(3, 1), .1)

    def test_uniform_default_unchanged(self):
        region, _ = polygon_region("r", [[0, 0], [2, 0], [2, 1], [0, 1]], [None] * 4, {}, .5)
        self.assertEqual(len(region["elements"]), 12)

    def test_graded_cut_faces_match(self):
        vertices = [[0, 0], [20, 0], [20, 4], [16, 4], [10, 10], [0, 10]]
        conditions = [("uu", [0, 0]), ("ut", [0, 0]), ("tt", [0, 0]), ("tt", [0, 0]), ("tt", [0, 0]), ("ut", [0, 0])]
        line = [[6, 10], [10, 6], [16, 4]]
        model = cut_model(vertices, conditions, line, dict(E=1, nu=.3, gamma=1), 1., end_spacing=.1)
        upper, lower = model["regions"]
        face = model["interfaces"][0]
        self.assertEqual(len(face["elements_a"]), len(face["elements_b"]))
        for ea, eb in zip(face["elements_a"], face["elements_b"]):
            pa = np.asarray(upper["vertices"])[upper["elements"][ea]][[0, 2]]
            pb = np.asarray(lower["vertices"])[lower["elements"][eb]][[2, 0]]
            np.testing.assert_allclose(pa, pb, atol=1e-12)
        uniform = cut_model(vertices, conditions, line, dict(E=1, nu=.3, gamma=1), 1.)
        self.assertGreater(len(upper["elements"]), len(uniform["regions"][0]["elements"]))


if __name__ == "__main__":
    unittest.main()
