"""Choose Dense or FMM using measured CPU cases and a process memory budget (MiB)."""

import argparse
import json
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "darcy2d": ["sizing_darcy2d.json"],
    "darcy3d": ["darcy3d.json", "sizing_darcy588.json"],
    "biot3d": ["biot3d.json", "sizing_biot192.json", "sizing_biot300.json"],
}


def measurements(case):
    by_size = {}
    for filename in FILES[case]:
        data = json.loads((HERE / filename).read_text())
        for row in data["runs"]:
            method = row["method"]
            if method not in ("dense", "fmm"):
                continue
            result = row["result"]
            size = result.get("panels", result.get("boundary_segments"))
            rss = result.get("peak_rss_KiB", result.get("peak_KiB"))
            record = by_size.setdefault(size, {}).setdefault(
                method, {"times": [], "rss": []}
            )
            if rss is not None:
                record["rss"].append(rss / 1024)
            if row["repeat"] > 0:
                record["times"].append(row["wall_seconds"])
    return by_size


def choose(samples, panels, memory_mib, reserve):
    if (
        panels < 1
        or not math.isfinite(memory_mib)
        or memory_mib <= 0
        or not 0 <= reserve < 100
    ):
        raise ValueError(
            "Positive panel count and finite process budget required; reserve is in [0, 100)."
        )
    sizes = sorted(samples)
    if not sizes[0] <= panels <= sizes[-1]:
        return {
            "status": "outside_measured_range",
            "measured_panels": sizes,
            "backend": None,
        }
    lo = max(n for n in sizes if n <= panels)
    hi = min(n for n in sizes if n >= panels)
    fraction = math.log(panels / lo) / math.log(hi / lo) if hi != lo else 0
    usable = memory_mib * (1 - reserve / 100)
    candidates = {}
    for method in ("dense", "fmm"):
        a, b = samples[lo][method], samples[hi][method]
        ta, tb = map(statistics.median, (a["times"], b["times"]))
        seconds = ta * (tb / ta) ** fraction
        rss = max(max(a["rss"]), max(b["rss"]))
        candidates[method] = dict(
            seconds=seconds,
            peak_mib=rss,
            within_budget=rss <= usable,
            minimum_repetitions=min(len(a["times"]), len(b["times"])),
        )
    fits = [m for m, r in candidates.items() if r["within_budget"]]
    backend = min(fits, key=lambda m: candidates[m]["seconds"]) if fits else None
    return dict(
        status="selected" if fits else "no_measured_fit",
        backend=backend,
        basis="measured" if lo == hi else "interpolated_time_endpoint_memory",
        panel_bracket=[lo, hi],
        usable_mib=usable,
        candidates=candidates,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=FILES)
    p.add_argument(
        "panels", type=int, help="Total boundary elements, not degrees of freedom"
    )
    p.add_argument(
        "memory_mib", type=float, help="Memory available to this process, in MiB"
    )
    p.add_argument(
        "--reserve-percent",
        type=float,
        default=20,
        help="User-adjustable budget reserve, default 20%%",
    )
    args = p.parse_args()
    try:
        result = choose(
            measurements(args.case), args.panels, args.memory_mib, args.reserve_percent
        )
    except ValueError as exc:
        p.error(str(exc))
    print(
        json.dumps(
            dict(
                case=args.case,
                panels=args.panels,
                memory_mib=args.memory_mib,
                reserve_percent=args.reserve_percent,
                **result
            ),
            indent=2,
            allow_nan=False,
        )
    )
