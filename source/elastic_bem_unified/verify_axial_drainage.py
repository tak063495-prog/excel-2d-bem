import numpy as np
from scipy.interpolate import CubicSpline
from elasticbem.axial_diffusion import AxialHeadHistory
from verify_hydro import (
    box,
    wall,
    insulated,
    constant,
    support,
    HydraulicRegion,
    FluidHistoryCell,
    backward_euler_seepage,
)
from elasticbem.seepage import HydraulicQuadratureCache


def drainage_run(n, steps):
    cache = HydraulicQuadratureCache()
    mesh = box(2, n)
    bc = insulated(mesh)
    for j in wall(mesh, 1.0):
        bc[j] = ("pressure", 0.0)
    k = 0.02
    S = 0.001
    T = 0.2
    dt = T / steps
    old = constant(1.0)
    grid = np.linspace(0, 1, 4 * n + 1)
    cumulative = 0.0
    stored = 1.0
    worst = 0.0
    observations = []
    m = (np.arange(100) + 0.5) * np.pi
    modes = np.cos(np.outer(grid, m))
    for step in range(steps):
        prior = old if isinstance(old, CubicSpline) else CubicSpline(grid, old(grid))
        coeffs = prior.c.copy() / 9.81
        coeffs[-1] += 1.0
        total = CubicSpline.construct_fast(coeffs, prior.x)
        oldp = AxialHeadHistory([1.0, 0.0], [0.0, 0.0], total, vertical=[1.0, 0.0])
        hist = FluidHistoryCell(support(2), oldp, 0.0, 0.0)
        sol = backward_euler_seepage(
            [HydraulicRegion(mesh, k, bc)],
            (),
            [[hist]],
            [S],
            [0],
            dt,
            vertical=[1.0, 0.0],
            kernel_cache=cache,
        )
        # Average over the cross-section, then conserve the weighted area integral.
        yn, yw = np.polynomial.legendre.leggauss(8)
        yp = (yn + 1) / 2
        yw = yw / 2

        def mean_pressure(xaxis):
            xx, yy = np.meshgrid(xaxis, yp, indexing="ij")
            points = np.c_[xx.ravel(), yy.ravel()]
            h = sol._head_at(0, points)
            return (9.81 * (h - 1)).reshape(len(xaxis), len(yp)) @ yw

        inside = mean_pressure(grid[1:-1])
        mask = np.concatenate(
            [np.arange(e * mesh.nfield, (e + 1) * mesh.nfield) for e in wall(mesh, 0.0)]
        )
        left = sol._operators[0].area[mask] @ (sol.pressure[0][mask] - 9.81)
        spline = CubicSpline(
            grid, np.r_[left, inside, 0.0], bc_type=((1, 0.0), (2, 0.0))
        )
        gx, gw = np.polynomial.legendre.leggauss(16)
        target_mean = 0.5 * gw @ mean_pressure((gx + 1) / 2)
        correction = 1.5 * (target_mean - spline.integrate(0, 1))
        old = CubicSpline(
            grid,
            spline(grid) + correction * (1 - grid**2),
            bc_type=((1, 0.0), (2, -2 * correction)),
        )
        dq = dt * sol.net_boundary_flux[0]
        change = S * (old.integrate(0, 1) - stored)
        worst = max(worst, abs(change + dq) / max(1e-12, abs(change) + abs(dq)))
        stored = old.integrate(0, 1)
        cumulative += dq
        if (4 * (step + 1)) % steps == 0:
            time = (step + 1) * dt
            amp = (
                2
                * (-1.0) ** np.arange(len(m))
                / m
                * np.exp(-k * m * m * time / (9.81 * S))
            )
            exact = modes @ amp
            drainage = S * (1 - np.sum(amp * np.sin(m) / m))
            observations.append(
                dict(
                    time=time,
                    pressure_relative=float(
                        np.linalg.norm(old(grid) - exact) / np.linalg.norm(exact)
                    ),
                    outflow_relative=float(abs(cumulative - drainage) / drainage),
                )
            )
    return dict(
        observations=observations,
        max_observed_pressure=max(row["pressure_relative"] for row in observations),
        max_observed_outflow=max(row["outflow_relative"] for row in observations),
        divisions=n,
        steps=steps,
        worst_increment_mass=worst,
        cumulative_mass=abs(S * (stored - 1) + cumulative)
        / max(cumulative + S * (1 - stored), 1e-12),
        pressure_relative=np.linalg.norm(old(grid) - exact) / np.linalg.norm(exact),
        outflow_relative=abs(cumulative - drainage) / drainage,
    )


if __name__ == "__main__":
    import argparse, json

    parser = argparse.ArgumentParser(
        description="Single-drain BEM backward-Euler history against the Fourier series"
    )
    parser.add_argument("divisions", type=int)
    parser.add_argument("steps", type=int)
    args = parser.parse_args()
    print(json.dumps(drainage_run(args.divisions, args.steps), indent=2))
