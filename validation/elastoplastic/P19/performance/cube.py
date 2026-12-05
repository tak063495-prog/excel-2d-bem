"""Three-dimensional homogeneous undrained affine cube with a prescribed eigenstress."""

import json, sys, time
from pathlib import Path
import numpy as np
from verify_hydro import peak_kib
from verify_hydro import region, support, insulated, constant
from elasticbem import Mesh
from elasticbem.poroelastic import OneWayElasticity
from elasticbem.hydro_bem import FixedStressBEM
from elasticbem.seepage import HydraulicRegion
from elasticbem.biot_domain import BiotDomainStep


def run(backend, order, n, panel_order=2, *, boundary_fields=False, projection_mib=32):
    alpha, S = 0.7, 0.003
    spec, _ = region("cube", 3, n=n, order=panel_order, E=1000.0, nu=0.2)
    spec["material"]["gamma"] = alpha * 9.81
    mesh = Mesh(spec["vertices"], spec["elements"], 3, panel_order)
    strain = np.diag([-0.004, 0.001, 0.0])
    spec["boundary_conditions"] = [
        dict(
            elements=[i],
            type=["u"] * 3,
            values=(
                mesh.x[i * mesh.nfield : (i + 1) * mesh.nfield] @ strain.T
            ).tolist(),
        )
        for i in range(mesh.ne)
    ]
    mech = OneWayElasticity(
        dict(dimension=3, regions=[spec], solver=dict(backend="dense"))
    )
    mesh = mech.actions.regions[0]["mesh"]
    model = FixedStressBEM(
        mech,
        [HydraulicRegion(mesh, 0.15, insulated(mesh))],
        (),
        [[support(3)]],
        [S],
        [alpha],
    )
    old = model.state_from_fields([lambda x: 9.81 * (1 - x[:, 2])], [constant(0.0)])
    P = np.diag([0.02, 0.01, -0.01])
    start = time.perf_counter()
    step = BiotDomainStep(
        model,
        old,
        [0.0],
        0.2,
        eigenstress=[P],
        order=order,
        backend=backend,
        **(
            {"fmm_projection_mib": projection_mib}
            if projection_mib != 32 and backend == "fmm"
            else {}
        ),
    )
    x = np.array([[0.3, 0.4, 0.6], [0.5, 0.5, 0.5], [0.7, 0.65, 0.35]])
    field = step.evaluate(x, backend=backend)
    p = 9.81 * (1 - x[:, 2]) - alpha * np.trace(strain) / S
    out = dict(
        backend=backend,
        order=order,
        panel_order=panel_order,
        panels=mesh.ne,
        seconds=time.perf_counter() - start,
        boundary_residual=step.residual,
        displacement_error_m=float(np.max(abs(field[:, :3] - x @ strain.T))),
        pressure_error_kPa=float(max(abs(field[:, 3] - p))),
        values=field.tolist(),
        peak_rss_KiB=peak_kib(),
        solver_stats=getattr(step, "fmm_stats", {}),
        far_pairs=getattr(step, "fmm_stats", {}).get("far_pairs"),
    )
    print(out, flush=True)
    if boundary_fields:
        # Pressure and the three reaction components are the unknown boundary
        # traces on the displacement-controlled, insulated cube.
        out["boundary_pressure_kPa"] = step.state[:, 3].tolist()
        out["boundary_traction_kPa"] = step.loads[:, :3].tolist()
    return out


if __name__ == "__main__":
    Path(sys.argv[4]).write_text(
        json.dumps(
            run(
                sys.argv[1],
                int(sys.argv[2]),
                int(sys.argv[3]),
                int(sys.argv[5]) if len(sys.argv) > 5 else 2,
                boundary_fields=True,
                projection_mib=int(sys.argv[6]) if len(sys.argv) > 6 else 32,
            ),
            indent=2,
        )
        + "\n"
    )
