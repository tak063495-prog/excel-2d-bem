"""Drained construction history and independent incremental strip settlement."""
import argparse
import csv
import json
from pathlib import Path
from elasticbem.ground_stages import construction, strip_profile, halfplane_profile


def run(settings):
    options = dict(settings)
    footing = options.pop("footing", None)
    halfplane = options.pop("halfplane", None)
    data = construction(**options)
    if halfplane is not None:
        data["halfplane"] = halfplane_profile(**halfplane)
    if footing is not None:
        data["footing"] = strip_profile(options["layers"], **footing)
    return data


def write_outputs(data, output):
    output.mkdir(parents=True, exist_ok=False)
    (output/"report.json").write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False),
                                      encoding="utf-8")
    with (output/"stages.csv").open("x", newline="", encoding="utf-8-sig") as f:
        rows = csv.writer(f)
        rows.writerow(["stage", "top_m", "bottom_m", "total_bottom_kPa", "water_bottom_kPa",
                       "effective_bottom_kPa", "horizontal_effective_bottom_kPa",
                       "increment_in_layer_mm", "cumulative_at_top_mm", "horizontal_tension"])
        for index, step in enumerate(data["stages"]):
            for part in step["profile"]:
                rows.writerow([index, *part["depth_m"], part["total_vertical_kPa"][1],
                               part["water_kPa"][1], part["effective_vertical_kPa"][1],
                               part["effective_horizontal_kPa"][1], 1000*part["increment_m"],
                               1000*part["movement_at_top_m"], int(step["tension_warning"])])
    if "footing" in data:
        with (output/"settlement.csv").open("x", newline="", encoding="utf-8-sig") as f:
            rows = csv.writer(f)
            rows.writerow(["x_m", "settlement_mm"])
            rows.writerows((x, s*1000) for x, s in zip(data["footing"]["x_m"], data["footing"]["settlement_m"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_outputs(run(json.loads(args.input.read_text(encoding="utf-8-sig"))), args.output)
