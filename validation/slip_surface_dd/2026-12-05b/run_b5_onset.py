"""Item 5 follow-up: why V5 runs at F ~ 0.42 while the stress ratios are ~0.70.

In run_b5_v5v6.py the V5 strength factor is F = max(initial_stable_F, 1.05 * onset), where
"onset" = min(strength / |shear|) taken from the FIRST V4 trial (F = initial_stable_F). On the
sliding nodes of that trial |shear| = strength / F exactly, so the recorded onset equals the
trial factor itself (Case1: 0.40) - a circular diagnostic, not the first-slip factor.

This script records the non-circular first-slip factor from a BONDED (no-slip) contact solve
on the same elastic line, panels and grading as b5: local ratio r_i = (c + tan(phi) sigma_n) / |tau|
with the original c, tan(phi). F is a strength-reduction factor (c/F, tan(phi)/F), i.e. a load
level for the redistribution step, NOT a safety factor; R is the stress ratio with unreduced
strength. Read-only use of b5-v5-v6.json; output b5-onset.json.
"""
import json
import math
import time

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import HERE, write_json
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.geometry import cut_model
from elasticbem.slip_surface_dd.srm import force_balance
from run_v1 import MANIFEST

MATERIAL = {key: MANIFEST["material"][key] for key in ("E", "nu", "gamma")}
CONDITIONS = [(edge["type"], edge["values"]) for edge in MANIFEST["edges"]]
INITIAL = MANIFEST["proposed_search"]["initial_stable_F"]


def main():
    b5 = json.loads((HERE / "b5-v5-v6.json").read_text())
    path = HERE / "b5-onset.json"
    out = json.loads(path.read_text()) if path.exists() else dict(rows=[])
    done = {r["id"] for r in out["rows"]}
    spacing, end = b5["contact_spacing_m"], b5["contact_end_spacing_m"]
    for row in sorted(b5["rows"], key=lambda r: r["id"]):
        if row["id"] in done:
            continue
        index = int(row["id"][-1]) - 1
        case = MANIFEST["cases"][index]
        c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
        law = Coulomb(c, tanphi)
        t0 = time.time()
        problem = ClosedInterface(cut_model(MANIFEST["vertices"], CONDITIONS, np.asarray(row["elastic_line_m"]),
                                            MATERIAL, spacing, end_spacing=end))
        result = problem.solve(Coulomb(1e9, 0.))
        force = force_balance(problem, result)
        shear, normal = np.abs(result.shear), np.asarray(result.compression)
        sig = shear > 1e-8
        local = law.strength(normal[sig]) / shear[sig]
        R = row["elastic_ratio"]
        rec = dict(id=row["id"], elastic_ratio=R, initial_stable_F=INITIAL[index],
                   recorded_onset_circular=row["v5"]["onset"], v5_factor_used=row["v5"]["factor"],
                   bonded_first_slip_factor=float(local.min()),
                   bonded_local_ratio_percentiles={p: float(np.percentile(local, p)) for p in (0, 5, 25, 50, 75, 95)},
                   bonded_nodes=int(sig.sum()), nodes_below_v5_factor=int((local < row["v5"]["factor"]).sum()),
                   nodes_below_R=int((local < R).sum()),
                   bonded_ratio_resultant=float(law.strength(normal).sum() / np.abs(result.shear).sum()),
                   bonded_converged=bool(result.report["converged"]),
                   bonded_max_force_rel=max(f["relative_error"] for f in force), seconds=time.time() - t0)
        out["rows"].append(rec)
        write_json("b5-onset.json", out)
        print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
