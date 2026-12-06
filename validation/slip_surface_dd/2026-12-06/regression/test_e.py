"""Session 7 regression: GRAVITY_WORKERS gives the bit-identical gravity load vector on a small planar cut model;
the stored whole-surface limits (extrapolated F at mechanism, arc-length, chords .25/.125/.0625) and V5/V6 pass."""
import json, os, sys, unittest
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "d"), os.path.join(HERE, "..", "dense_reference")]
import numpy as np


class E(unittest.TestCase):
    def test_gravity_workers_identical(self):
        import copy
        from elasticbem.model import build
        from elasticbem.gravity import boundary_rhs
        from elasticbem.slip_surface_dd.geometry import cut_model
        from run_c2_verify_opening import MATERIAL, CONDITIONS
        from run_v1 import MANIFEST
        line = np.array([[6.0, 10.0], [16.0, 4.0]])  # planar cut, coarse panels (fast)
        regions = build(copy.deepcopy(cut_model(MANIFEST["vertices"], CONDITIONS, line, MATERIAL, 1.0)))[0]
        out = {}
        for wk in ("1", "4"):
            os.environ["GRAVITY_WORKERS"] = wk
            out[wk] = [boundary_rhs(g["mesh"], g["mat"])[0] for g in regions]
        os.environ["GRAVITY_WORKERS"] = "1"
        for a, b in zip(out["1"], out["4"]):
            self.assertTrue(np.array_equal(a, b))

    def test_limits_and_v5v6(self):
        d = json.load(open(os.path.join(HERE, "..", "dense_reference", "e-limit-final.json")))
        # fix B (2026-12-06 11h, user approval 10:59 JST); before fix B: Case2 1.315508, Case3 1.183223, Case4 2.273622
        want = {"Case1": 0.682727, "Case2": 1.315265, "Case3": 1.183091, "Case4": 2.273188}
        for c, v in want.items():
            self.assertAlmostEqual(d[c]["limit"], v, places=5)
            self.assertEqual(d[c]["V5_V6"], "合格")
            self.assertLessEqual(d[c]["distance"], .05)


if __name__ == "__main__":
    unittest.main(verbosity=2)
