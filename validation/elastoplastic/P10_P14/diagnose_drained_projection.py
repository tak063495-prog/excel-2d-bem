"""Reproduce the pressure-projection contribution to the rejected first increment.
Run with PYTHONPATH=source/elastic_bem_unified from the repository root.
"""
from unittest.mock import patch
import numpy as np
import drained_probe


def diagnose(subdivisions):
    make_region = drained_probe.region
    with patch.object(drained_probe, "region", lambda name, d: make_region(name, d, n=subdivisions)):
        try:
            drained_probe.main()
        except RuntimeError as error:
            if "independent mass ledger" not in str(error):
                raise
            frame = error.__traceback__
            while frame.tb_next:
                frame = frame.tb_next
            state = frame.tb_frame.f_locals
        else:
            raise RuntimeError("Expected the original coarse increment to be rejected")
    fluid = state["fluid"]
    op = fluid._operators[0]
    projected = state["self"].cells[0][0].integral(state["p"])
    for order in (10, 16):
        nodes, weights = np.polynomial.legendre.leggauss(order)
        axis = (nodes + 1) / 2
        points = np.array(np.meshgrid(axis, axis)).reshape(2, -1).T
        double, single = op.boundary_rows(points)
        ref = fluid._reference_head[0]
        head = ref - double @ (fluid.head[0] - ref) - single @ fluid.flux[0] / op.k
        head += op.source_action(points, fluid._sources[0])
        pressure = 9.81 * (head - points[:, 0])
        mean = (np.outer(weights, weights).ravel() / 4) @ pressure
        correction = .001 * (mean - projected)
        print(subdivisions, order, projected, mean, state["residual"], state["residual"] + correction)


if __name__ == "__main__":
    print("boundary_n volume_order projected_kPa integrated_kPa original_m3_per_m audited_m3_per_m")
    for n in (1, 2):
        diagnose(n)
