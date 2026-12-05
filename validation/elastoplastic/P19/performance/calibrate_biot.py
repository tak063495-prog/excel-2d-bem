"""Validate cold Biot trials against Dense, then generate a selector calibration."""

import argparse
import json
from itertools import product
from pathlib import Path
import platform
import statistics
import sys

import numpy as np
import scipy


def direct_interior_difference(n, delta_pressure, delta_traction):
    """Independent off-boundary layer evaluation on a 3x3x3 interior grid.

    Only the two unknown traces differ; prescribed displacement, flux, and
    the volume forcing are identical. Their contributions cancel exactly.
    """
    root = Path(__file__).resolve().parents[4]
    source = str(root / "source/elastic_bem_unified")
    if source not in sys.path:
        sys.path.insert(0, source)
    from generate_examples import region
    from elasticbem import Mesh
    from elasticbem.biot_kernel import BiotKernel
    from elasticbem.biot_collocation import coefficients

    spec, _ = region("cube", 3, n=n, order=0, E=1000.0, nu=0.2)
    mesh = Mesh(spec["vertices"], spec["elements"], 3, 0)
    shear = 1000.0 / (2 * (1 + 0.2))
    lame = 1000.0 * 0.2 / ((1 + 0.2) * (1 - 2 * 0.2))
    kernel = BiotKernel(3, shear, lame, 0.7, 0.003, 0.15 / 9.81, 0.2)
    param, w = mesh.regular_rule(8)
    positions, jac, normal = map(
        np.asarray, zip(*(mesh.geometry(e, param) for e in range(mesh.ne)))
    )
    area = jac * w
    maxima = np.zeros(4)
    # At this clearance the production direct representation uses its regular rule.
    assert 0.25 > 0.2 * max(mesh.element_length)
    for point in product((0.25, 0.5, 0.75), repeat=3):
        delta = np.zeros(4)
        for first in range(0, mesh.ne, 32):
            sl = slice(first, first + 32)
            G, D = coefficients(kernel, np.asarray(point) - positions[sl])
            delta += np.einsum(
                "eq,eqai,ei->a", area[sl], G[:, :, :, :3], delta_traction[sl]
            )
            delta += np.einsum(
                "eq,eqaj,eqj,e->a",
                area[sl],
                D[:, :, :, 3, :],
                normal[sl],
                delta_pressure[sl],
            )
        maxima = np.maximum(maxima, abs(delta))
    return maxima


def collect(paths):
    runs = []
    fields = {}
    trials = {}
    for path in paths:
        data = json.loads(path.read_text())
        if "runs" in data:
            if data["case"] != "biot3d" or not data["single"]:
                raise ValueError(f"{path}: expected a cold Biot comparison")
            rows = data["runs"]
            if len(rows) != 2 or {row["method"] for row in rows} != {"dense", "fmm"}:
                raise ValueError(f"{path}: expected one Dense and one FMM solve")
        else:
            rows = [data]
        for row in rows:
            result = row["result"]
            method = row["method"]
            n = row["n"]
            assert method == result["backend"] and method in ("dense", "fmm")
            assert result["panels"] == 12 * n * n and (
                result["order"],
                result["panel_order"],
            ) == (8, 0)
            assert result["boundary_residual"] <= 1e-8
            assert (
                result["displacement_error_m"] < 4e-5
                and result["pressure_error_kPa"] < 0.05
            )
            assert (
                np.isfinite(row["wall_seconds"])
                and row["wall_seconds"] > 0
                and result["peak_rss_KiB"] > 0
            )
            profile = method
            if method == "fmm":
                assert result["far_pairs"] > 0
                budget = result["solver_stats"].get("projection_budget_mib", 32)
                row["projection_mib"] = budget
                profile = f"fmm_{budget}mib"
            group = (n, profile)
            if "boundary_pressure_kPa" in result:
                trace = (
                    np.asarray(result.pop("boundary_pressure_kPa")),
                    np.asarray(result.pop("boundary_traction_kPa")),
                )
                assert trace[0].shape == (result["panels"],) and trace[1].shape == (
                    result["panels"],
                    3,
                )
                for a, b in zip(trace, fields.setdefault(group, trace)):
                    np.testing.assert_allclose(a, b, rtol=1e-6, atol=1e-8)
            trials.setdefault(group, []).append(row)
            runs.append(dict(row, repeat=len(trials[group]), trial_file=path.name))
    accuracy = {}
    medians = {}
    for (n, profile), rows in trials.items():
        medians.setdefault(n, {})[profile] = statistics.median(
            row["wall_seconds"] for row in rows
        )
        if profile == "dense":
            continue
        reference = np.asarray(trials[n, "dense"][0]["result"]["values"])
        delta = np.zeros_like(reference)
        for row in rows:
            value = np.asarray(row["result"]["values"])
            np.testing.assert_allclose(value, reference, rtol=1e-6, atol=1e-8)
            delta = np.maximum(delta, abs(value - reference))
        stat = dict(
            max_interior_pressure_difference_kPa=float(delta[:, 3].max()),
            max_interior_displacement_difference_m=float(delta[:, :3].max()),
        )
        for i, key in enumerate(
            (
                "max_boundary_pressure_difference_kPa",
                "max_boundary_traction_difference_kPa",
            )
        ):
            ref = fields[n, "dense"][i]
            actual = fields[n, profile][i]
            np.testing.assert_allclose(actual, ref, rtol=1e-6, atol=1e-8)
            stat[key] = float(np.max(abs(actual - ref)))
        differences = [a - b for a, b in zip(fields[n, profile], fields[n, "dense"])]
        grid = direct_interior_difference(n, *differences)
        assert max(grid[:3]) < 1e-8 and grid[3] < 1e-6
        stat["grid27_displacement_difference_m"] = float(max(grid[:3]))
        stat["grid27_pressure_difference_kPa"] = float(grid[3])
        accuracy.setdefault(n, {})[profile] = stat
    return dict(
        case="biot3d",
        platform=platform.platform(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads=1,
        medians_seconds=medians,
        accuracy=accuracy,
        runs=runs,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("trials", type=Path, nargs="+")
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(collect(args.trials), indent=2, allow_nan=False) + "\n"
    )
