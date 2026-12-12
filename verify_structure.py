"""Native ramp pressure, interchange and 3D equivalent stress regressions."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from native_checks import session
from verify_fmm import good, run
from verify_regression import reset
from elasticbem.model import solve_model


def main():
    with TemporaryDirectory() as folder, session("structure_regression.json") as (app, book, passed):
        reset(app, book)
        bc = book.Worksheets("境界条件")
        interior = book.Worksheets("内点結果")
        boundary = book.Worksheets("境界結果")
        good(app, book, "API_Solve")
        np.testing.assert_allclose(interior.Range("R6:S6").Value2[0],
                                   [np.sqrt(7900), 50], atol=.02)
        for tensor in (np.eye(3)*20, np.diag([15., 15., -30.]),
                       np.array([[1., 4., 7.], [4., 3., 1.], [7., 1., -4.]])):
            eigen = np.linalg.eigvalsh(tensor)
            vm = np.sqrt(1.5 * np.sum((eigen-eigen.mean())**2))
            xy, yz, zx = tensor[0, 1], tensor[1, 2], tensor[2, 0]
            actual = run(app, book, "StressMeasures", *map(float, [*tensor.diagonal(), xy, yz, zx]))
            np.testing.assert_allclose(np.ravel(actual), [vm, np.ptp(eigen)/2], atol=1e-6)
        passed("full tensor von Mises and half principal spread including plane strain")

        bc.Range("C9").Value2 = "p"
        bc.Range("I9:J9").Value2 = (("Y", 0.),)
        good(app, book, "API_Solve")
        t = np.array(boundary.Range("K6:L53").Value2, float)
        x = np.array(boundary.Range("E6:F53").Value2, float)
        right = np.isclose(x[:, 0], 1)
        assert right.sum() == 12
        np.testing.assert_allclose(t[right, 0], -100*(1-x[right, 1]), atol=1e-9)
        np.testing.assert_allclose(t[right, 1], 0, atol=1e-9)
        good(app, book, "API_Export", folder)
        model = json.loads((Path(folder)/"model.json").read_text(encoding="utf-8-sig"))
        model["solver"]["backend"] = "dense"
        _, _, tractions, info = solve_model(model)
        assert info["converged"]
        np.testing.assert_allclose(tractions[0], t, atol=.003)
        before = interior.Range("R6:S6").Value2
        good(app, book, "API_Import", folder)
        np.testing.assert_allclose(interior.Range("R6:S6").Value2, before, atol=1e-8)
        passed("triangular inward pressure, independent Python reactions and CSV stress recovery")

        bc.Range("J9").Value2 = 100
        assert "旧入力" in interior.Range("A3").Value2
        good(app, book, "API_Solve")
        np.testing.assert_allclose(interior.Range("I6").Value2, -100, atol=.01)
        bc.Range("I9").Value2 = "X"
        assert "境界幅" in run(app, book, "API_Generate", False)
        bc.Range("I9").ClearContents()
        assert "終値" in run(app, book, "API_Generate", False)
        bc.Range("F9").Value2 = 1
        assert "併用" in run(app, book, "API_Generate", False)
        reset(app, book)
        assert bc.Range("J9").Value2 is None
        passed("stale result invalidation, zero span, missing axis, mixed pressure and sample reset")


if __name__ == "__main__":
    main()
