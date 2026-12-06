import unittest

import numpy as np

from elasticbem.slip_surface_dd.search import SlipGraph


class SearchTests(unittest.TestCase):
    def test_global_ratio_with_sign_reversal(self):
        points = [[0, 0], [1, 0], [1, -1], [2, 0], [2, -1], [3, 0]]
        edges = [[0, 1], [0, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 5], [4, 5]]
        graph = SlipGraph(points, edges, [0], [5])
        shear = np.array([5, 3, -1, -2, 7, 2, 1, 3])
        stress = -(graph.tangents[:, :, None] * graph.normals[:, None, :] +
                   graph.normals[:, :, None] * graph.tangents[:, None, :]) * shear[:, None, None]
        stress = np.repeat(stress[:, None], graph.samples.shape[1], axis=1)
        result = graph.minimize(stress, 2, 0)
        paths = [[0, 2, 6], [0, 3, 7], [1, 4, 6], [1, 5, 7]]
        expected = min(2 * graph.lengths[path].sum() / (graph.lengths[path] @ shear[path])
                       for path in paths)
        self.assertAlmostEqual(result.ratio, expected, places=12)
        self.assertEqual(result.nodes, (0, 2, 3, 5))

    def test_reject_nonpositive_total_driving(self):
        graph = SlipGraph([[0, 0], [1, 0]], [[0, 1]], [0], [1])
        with self.assertRaisesRegex(ValueError, "positive net"):
            graph.minimize(np.zeros((1, 3, 2, 2)), 1, 0)


if __name__ == "__main__":
    unittest.main()
