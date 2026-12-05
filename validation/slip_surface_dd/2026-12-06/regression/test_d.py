"""D (circle / log-spiral) helpers: the entry/exit-fixed family reproduces a circle and a log-spiral exactly; Spencer on
the straight planar cut equals the rigid-wedge LE (1.090259 / 3.055901); the stored chord study keeps F at the
mechanism decreasing with the chord and the post-mechanism rise halving with the chord."""
import json
import math
import sys
import unittest
from pathlib import Path

H = Path(__file__).resolve().parents[1] / "d"
sys.path.insert(0, str(H))
import numpy as np  # noqa: E402

from common_d import curve, fit  # noqa: E402
from le_d import spencer  # noqa: E402


class D(unittest.TestCase):
    def test_fit_recovers_shapes(self):
        E, X = np.array([6., 10.]), np.array([16., 4.])
        for tphi in (0., math.tan(math.radians(25))):
            pts, c, r0, _ = curve(E, X, 1.1, tphi, n=300)
            f = fit(pts, tphi)
            self.assertAlmostEqual(f["dtheta_rad"], 1.1, delta=1e-4)
            self.assertLess(f["dev_orig_to_fit_max_m"], 1e-3)
            r = np.linalg.norm(pts - c, axis=1)
            self.assertAlmostEqual(r[-1] / r[0], math.exp(1.1 * tphi), delta=1e-9)

    def test_spencer_planar_wedge(self):
        line = np.array([[6., 10.], [16., 4.]])
        for c, phi, ref in ((10, 5, 1.090259), (20, 35, 3.055901)):
            sp = spencer(line, c, math.tan(math.radians(phi)))
            self.assertLess(abs(sp["F"] / ref - 1), 2e-6)

    def test_chord_study_stored(self):
        d = json.loads((H / "d4-tolerance-v5v6.json").read_text())
        for cid, v in d.items():
            lv = v["levels"]
            self.assertEqual([l["chord_m"] for l in lv], [.25, .125, .0625])
            self.assertTrue(lv[0]["F_mech"] > lv[1]["F_mech"] > lv[2]["F_mech"], cid)
            for a, b in zip(lv, lv[1:]):
                self.assertLess(abs(b["dF_dm_per_m"] / a["dF_dm_per_m"] - .5), .05, cid)
            self.assertFalse(v["tolerance_rule"]["relax_to_1e5"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
