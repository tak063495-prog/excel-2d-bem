"""follow2 tension option (2026-12-06): block (compressed, c > 0) gives the same limit 1.4 for cutoff / closed / mc_cap;
the stored planar no-cut-off runs meet the rigid-wedge LE (mc_cap within 1e-5, closed above LE by < 0.2 %)."""
import json
import sys
import unittest
from pathlib import Path

H = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(H), str(H.parent / "2026-12-05")]
from elasticbem.slip_surface_dd.contact import ClosedInterface  # noqa: E402
from elasticbem.slip_surface_dd.opening import OpeningInterface  # noqa: E402
from test_contact import LAW, block_model  # noqa: E402


class TensionOption(unittest.TestCase):
    def test_block_all_modes(self):
        driving = 4.
        model, sn = block_model(0, driving)
        up = model["regions"][0]
        up["boundary_conditions"][1]["type"] = list("tt")
        up["boundary_conditions"][1]["values"] = [driving, sn]
        op = OpeningInterface(ClosedInterface(model))
        ref = LAW.strength(-sn) / driving
        for mode in ("cutoff", "closed", "mc_cap"):
            steps, status = op.follow2(LAW, control="arclength", tension=mode, max_steps=400)
            self.assertEqual(status, "PLATEAU", mode)
            self.assertAlmostEqual(max(s["F"] for s in steps) / ref, 1., delta=1e-7, msg=mode)

    def test_planar_stored(self):
        le = {"Case1": 1.090259, "Case4": 3.055901}
        for cid, ref in le.items():
            m = json.loads((H / f"c7-tension-planar-{cid}-mc_cap.json").read_text())["summary"]
            c = json.loads((H / f"c7-tension-planar-{cid}-closed.json").read_text())["summary"]
            self.assertTrue(m["limit_reached"] and c["limit_reached"])
            self.assertLess(abs(m["F_max"] / ref - 1), 1e-5)
            self.assertTrue(0 < c["F_max"] / ref - 1 < 2e-3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
