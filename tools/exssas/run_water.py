"""Solve a transient free water table or a coupled BEM consolidation history."""
import argparse
import csv
import json
from pathlib import Path
from elasticbem.biot import consolidate
from elasticbem.unconfined import unconfined


def run(settings):
    data = dict(settings)
    kind = data.pop("analysis")
    if kind not in ("biot", "unconfined"):
        raise ValueError("Expected biot or unconfined")
    return (consolidate if kind == "biot" else unconfined)(**data)


def export(settings, out):
    result = run(settings)
    result["inputs"] = settings
    raw = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
    out.mkdir(parents=True, exist_ok=False)
    (out/"report.json").write_text(raw+"\n", encoding="utf-8")
    with (out/"history.csv").open("x", newline="", encoding="utf-8-sig") as stream:
        w = csv.writer(stream)
        if settings["analysis"] == "biot":
            w.writerow(["time_s", "x_m", "depth_m", "surface_settlement_mm", "excess_kPa",
                        "effective_xx_kPa", "effective_yy_kPa", "shear_xy_kPa",
                        "cumulative_balance_error_m2"])
            for step in result["steps"]:
                for index, pressure in enumerate(step["excess_kPa"]):
                    i, j = divmod(index, len(result["x_m"]))
                    w.writerow([step["time_s"], result["x_m"][j], result["depth_m"][i],
                                step["surface_settlement_m"][j]*1000, pressure,
                                *step["effective_xx_yy_xy_kPa"][index], step["cumulative_balance_error_m2"]])
        else:
            w.writerow(["time_s", "x_m", "head_m", "left_flux_m2_s", "right_flux_m2_s",
                        "left_gradient", "right_gradient", "balance_error_m2"])
            for step in result["steps"]:
                for i, x in enumerate(result["x_m"]):
                    w.writerow([step["time_s"], x, step["head_m"][i],
                                *step["face_discharge_m2_s"][i:i+2], *step["gradient"][i:i+2],
                                step["balance_error_m2"]])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(json.loads(args.input.read_text(encoding="utf-8-sig")), args.output)
