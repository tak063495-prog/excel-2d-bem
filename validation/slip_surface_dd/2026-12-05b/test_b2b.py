"""Unit checks for the item-2 decomposition helpers (run_b2b_case3_decomp.py)."""
import math
import unittest

import numpy as np

from run_b2b_case3_decomp import integrals, segments


class Decomposition(unittest.TestCase):
    def test_segments_preserve_length(self):
        line = np.array([[0, 0], [3, -4], [3.05, -4]], float)
        mids, tang, lens = segments(line, step=.1)
        self.assertAlmostEqual(lens.sum(), 5.05, places=12)
        self.assertTrue(np.allclose(np.linalg.norm(tang, axis=1), 1))
        self.assertTrue(np.all(lens <= .1 + 1e-12))

    def test_geostatic_shear_on_inclined_plane(self):
        sv, k0 = 100., .3 / .7
        stress = np.array([[[-k0 * sv, 0], [0, -sv]]])
        flat = integrals(stress, np.array([[1., 0]]), np.array([1.]), 10., 0.)
        self.assertAlmostEqual(flat["drive"], 0., places=12)
        t = np.array([[1, -1]]) / math.sqrt(2)  # 45 deg downward
        inc = integrals(stress, t, np.array([1.]), 0., 1.)
        self.assertAlmostEqual(abs(inc["drive"]), (sv - k0 * sv) / 2, places=10)
        self.assertAlmostEqual(inc["resist"], (sv + k0 * sv) / 2, places=10)


if __name__ == "__main__":
    unittest.main()
