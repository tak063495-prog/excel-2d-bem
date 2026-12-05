"""Manufactured planar sliding block under displacement control."""
import unittest

import numpy as np
from threadpoolctl import threadpool_limits

from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import polygon_region
from run_v1 import write_json


LAW = Coulomb(2, .3)
E = 10000.
NU = .25
MU = 4000.
LAM = 4000.
HEIGHT = 2.
RECORDS = []


def block_model(top_motion, shear, closure=.002):
    normal_stress = -(LAM + 2 * MU) * closure / HEIGHT
    sigma_x = -LAM * closure / HEIGHT
    left, right = ("tt", [-sigma_x, -shear]), ("tt", [sigma_x, shear])
    top = ("uu", [top_motion, -closure])
    bottom = ("uu", [0, 0])
    materials = dict(E=E, nu=NU)
    a, sa = polygon_region("upper", [(-1, 0), (1, 0), (1, 1), (-1, 1)],
                           [None, right, top, left], materials, .5)
    b, sb = polygon_region("lower", [(-1, -1), (1, -1), (1, 0), (-1, 0)],
                           [bottom, right, None, left], materials, .5)
    interface = dict(region_a="upper", region_b="lower", elements_a=sa[0],
                     elements_b=sb[2][::-1])
    return dict(dimension=2, state="plane_strain", solver=dict(backend="dense"),
                regions=[a, b], interfaces=[interface]), normal_stress


class ContactTests(unittest.TestCase):
    def compare(self, motion, last=0., closure=.002):
        compression = (LAM + 2 * MU) * closure / HEIGHT
        capacity = LAW.strength(compression)
        shear = float(np.clip(MU * (motion - last) / HEIGHT, -capacity, capacity))
        expected_jump = motion - shear * HEIGHT / MU
        model, _ = block_model(motion, shear, closure)
        problem = ClosedInterface(model)
        history = np.full(problem.count, last)
        result = problem.solve(LAW, previous_jump=history)
        self.assertTrue(result.report["converged"], result.report)
        np.testing.assert_allclose(history, last, rtol=0, atol=0)
        np.testing.assert_allclose(result.shear, -shear, rtol=0, atol=1e-7)
        np.testing.assert_allclose(result.compression, compression, rtol=0, atol=1e-7)
        np.testing.assert_allclose(result.jump, expected_jump, rtol=0, atol=1e-10)
        self.assertTrue(np.all(result.sliding == (abs(expected_jump - last) > 1e-10)))
        traction_balance = max(np.max(abs(result.traction[a][i] + result.traction[b][j]))
                               for a, i, b, j in problem.boundary.pairs)
        self.assertLessEqual(traction_balance, 1e-7)
        RECORDS.append(dict(motion=motion, previous_jump=last, model=model,
                            expected_shear_on_upper=-shear, expected_jump=expected_jump,
                            expected_compression=compression, shear=result.shear, compression=result.compression,
                            jump=result.jump, sliding=result.sliding, action_reaction=traction_balance,
                            report=result.report))

    def test_stick(self):
        self.compare(.001)

    def test_forward_slide(self):
        self.compare(.008)

    def test_backward_slide(self):
        self.compare(-.008)

    def test_reverse_with_history(self):
        self.compare(.002, last=.0052)

    def test_unloading_sticks(self):
        self.compare(.006, last=.0052)

    def test_opening_unresolved_and_history_untouched(self):
        model, _ = block_model(0, 0, closure=-.002)
        problem = ClosedInterface(model)
        history = np.zeros(problem.count)
        result = problem.solve(LAW, previous_jump=history)
        self.assertFalse(result.report["converged"])
        self.assertGreater(result.report["tension_relative"], 0)
        np.testing.assert_array_equal(history, np.zeros(problem.count))
        RECORDS.append(dict(mode="tensile reaction rejected", model=model, report=result.report))

    def test_strength_reduction_and_effective_stress(self):
        reduced = LAW.reduced(2.)
        self.assertAlmostEqual(reduced.strength(12, 4), (2 + .3 * 8) / 2)
        self.assertAlmostEqual(reduced.strength(12, 14), 1)
        with self.assertRaises(ValueError):
            LAW.reduced(0)


def dp_diagnostic():
    rows = []
    for phi, c in [(0., 1.), (5., 10.), (25., 10.), (5., 20.), (35., 20.)]:
        angle = np.deg2rad(phi)
        sin_phi, cos_phi = np.sin(angle), np.cos(angle)
        scale = 1 / np.sqrt(1 + sin_phi**2 / 3)
        equivalent = np.arcsin(scale * sin_phi)
        rows.append(dict(phi_deg=phi, c_kPa=c, alpha_mc_psi0=sin_phi / 3, k_mc_psi0=c * cos_phi,
                         alpha_inscribed=scale * sin_phi / 3, k_inscribed=scale * c * cos_phi,
                         radius_ratio_at_fixed_I1_when_positive=scale,
                         equivalent_phi_deg=np.rad2deg(equivalent),
                         equivalent_cohesion_ratio=scale * cos_phi / np.cos(equivalent)))
    return rows


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        tests = unittest.defaultTestLoader.loadTestsFromTestCase(ContactTests)
        run = unittest.TextTestRunner(verbosity=2).run(tests)
    write_json("v3.json", dict(total=run.testsRun, failures=len(run.failures), errors=len(run.errors),
                               cases=RECORDS, dp_comparison=dp_diagnostic()))
    raise SystemExit(not run.wasSuccessful())
