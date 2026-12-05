"""Choose Dense or FMM using measured CPU cases and a process memory budget (MiB)."""

import argparse
import json
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "darcy2d": ["sizing_darcy2d.json"],
    "darcy3d": ["darcy3d_recalibrated.json"],
    "biot3d": [
        "biot3d.json",
        "biot3d_large.json",
    ],
}


def measurements(case, fmm3d="auto"):
    by_size = {}
    files = FILES[case]
    if case == "darcy3d":
        if fmm3d == "auto":
            try:
                from fmm3dpy import lfmm3d
            except (ImportError, OSError):
                fmm3d = "absent"
            else:
                fmm3d = "installed"
        native_file = "darcy3d_native.json"
        files = [native_file] if fmm3d == "installed" else [*files, native_file]
    for filename in files:
        data = json.loads((HERE / filename).read_text())
        for row in data["runs"]:
            method = row["method"]
            if method not in ("dense", "fmm"):
                continue
            result = row["result"]
            size = result.get("panels", result.get("boundary_segments"))
            # Without the native library, retain calibrated Chebyshev timings
            # and use the latest Dense measurements throughout the wider range.
            if case == "darcy3d" and fmm3d == "absent":
                expected_method = "dense" if filename == native_file else "fmm"
                if method != expected_method:
                    continue
            rss = result.get("peak_rss_KiB", result.get("peak_KiB"))
            budget = (
                row.get("projection_mib", 32)
                if case == "biot3d" and method == "fmm"
                else None
            )
            profile = (
                f"fmm_{budget}mib" if budget is not None and budget != 32 else method
            )
            record = by_size.setdefault(size, {}).setdefault(
                profile,
                {
                    "backend": method,
                    "projection_mib": budget,
                    "times": [],
                    "rss": [],
                    "engine": result.get(
                        "engine",
                        (
                            "chebyshev"
                            if case == "darcy3d" and method == "fmm"
                            else method
                        ),
                    ),
                },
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
    usable = memory_mib * (1 - reserve / 100)
    candidates = {}
    methods = {"dense", "fmm"}.union(*(s.keys() for s in samples.values()))
    for method in sorted(methods):
        calibrated = [n for n in sizes if method in samples[n]]
        if not calibrated or not calibrated[0] <= panels <= calibrated[-1]:
            candidates[method] = dict(
                eligible=False, reason="no_calibration_for_installed_engine"
            )
            continue
        left = max(n for n in calibrated if n <= panels)
        right = min(n for n in calibrated if n >= panels)
        fraction = (
            math.log(panels / left) / math.log(right / left) if left != right else 0.0
        )
        a, b = samples[left][method], samples[right][method]
        ta, tb = map(statistics.median, (a["times"], b["times"]))
        seconds = ta * (tb / ta) ** fraction
        rss = max(max(a["rss"]), max(b["rss"]))
        candidates[method] = dict(
            backend=a.get("backend", method),
            engine=(
                "biot_chebyshev"
                if a.get("projection_mib") is not None
                else a.get("engine", method)
            ),
            panel_bracket=[left, right],
            seconds=seconds,
            peak_mib=rss,
            within_budget=rss <= usable,
            minimum_repetitions=min(len(a["times"]), len(b["times"])),
        )
        if a.get("projection_mib") is not None:
            candidates[method]["fmm_projection_mib"] = a["projection_mib"]
    fits = [m for m, r in candidates.items() if r.get("within_budget", False)]
    profile = min(fits, key=lambda m: candidates[m]["seconds"]) if fits else None
    selected = candidates.get(profile, {})
    options = (
        {"fmm_projection_mib": selected["fmm_projection_mib"]}
        if "fmm_projection_mib" in selected
        else {}
    )

    return dict(
        status="selected" if fits else "no_measured_fit",
        backend=selected.get("backend"),
        solver_options=options,
        selected_profile=profile,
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
    p.add_argument(
        "--fmm3d",
        choices=("auto", "installed", "absent"),
        default="auto",
        help="3D Darcy CPU library on the target host (default: check locally)",
    )
    args = p.parse_args()
    try:
        result = choose(
            measurements(args.case, args.fmm3d),
            args.panels,
            args.memory_mib,
            args.reserve_percent,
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
                **result,
            ),
            indent=2,
            allow_nan=False,
        )
    )
