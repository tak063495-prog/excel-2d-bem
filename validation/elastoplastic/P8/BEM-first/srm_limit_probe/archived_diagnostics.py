"""Summarize already accepted increments without inferring stability from them."""
import argparse
import json
from pathlib import Path

import numpy as np


def cell_area(vertices):
    x = np.asarray(vertices, dtype=float)
    x = x-x[0]
    return abs(np.sum(x[:, 0]*np.roll(x[:, 1], -1)-x[:, 1]*np.roll(x[:, 0], -1)))/2


def measure_increment(previous, current, area):
    old, new = (frame["coupled"]["plastic_states"] for frame in (previous, current))
    increment = np.asarray([np.asarray(b["plastic_strain"])-a["plastic_strain"]
                            for a, b in zip(old, new)])
    size = np.linalg.norm(increment, axis=(1, 2))
    work = np.einsum("nij,nij->n", np.asarray([s["stress"] for s in new]), increment)
    weighted = size*area
    order = np.argsort(-size)
    top = order[:max(1, int(np.ceil(len(size)*.1)))]
    return dict(F=current["strength_factor"], increment_norm_max=float(max(size)),
                active_area_fraction=float(np.sum(area[size>1e-10])/np.sum(area)),
                top_cells=top.tolist(), top_share_of_increment=float(
                    weighted[top].sum()/max(weighted.sum(), 1e-300)),
                integrated_signed_plastic_work_kN=float(area@work))


def main(output):
    p8 = Path(__file__).resolve().parents[2]
    bem = p8/"BEM-first"
    witnesses = json.loads((bem/"figures_states/report.json").read_text())["cases"]
    report = dict(Fs=None, cases={})
    for case in range(1, 5):
        folder = (p8/"Case3_typed_continuation" if case == 3
                  else bem/"B1"/f"Case{case}_aligned_h05")
        model = json.loads((folder/"input.json").read_text())
        frames = json.loads((folder/"accepted.json").read_text())["frames"]
        area = np.asarray([cell_area(s["vertices"]) for s in model["regions"][0]["plastic_support"]])
        last = next(x for x in witnesses if x["case"] == case)
        if len(frames[-1]["coupled"]["plastic_states"]) != len(area):
            raise ValueError("Expected one P0 state per support")
        row = dict(Fs=None, archived_equilibrium_F=frames[-1]["strength_factor"],
                   increments=[measure_increment(a, b, area) for a, b in zip(frames[-4:-1], frames[-3:])],
                   independent_saved_audit_status=last["independent_audit_status"],
                   independent_saved_audit_scope=last["audit_scope"])
        if case != 3:
            coarse = bem/"B1"/f"Case{case}_aligned_h1"/"accepted.json"
            coarse_F = json.loads(coarse.read_text())["frames"][-1]["strength_factor"]
            row["coarse_archived_equilibrium_F"] = coarse_F
            row["archived_equilibrium_root_difference_relative_to_finer"] = (
                abs(coarse_F-row["archived_equilibrium_F"])/row["archived_equilibrium_F"])
        else:
            steps = json.loads((folder/"report.json").read_text())["steps"]
            curve = [(s["strength_factor"], -s["control"]["target"]) for s in steps]
            row["displacement_control"] = [
                dict(F=F, downward_m=u,
                     secant_dF_per_m_down=None if i==0 else (F-curve[i-1][0])/(u-curve[i-1][1]))
                for i, (F,u) in enumerate(curve)]
        report["cases"][f"Case{case}"] = row
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
