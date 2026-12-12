"""Compare sampled limit-equilibrium surfaces with a separate BEM SRM record."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from exssas_ground import audit_geometry, read_ground
from limit_equilibrium import search, sensitivity
from elasticbem.precision import json_safe


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def load_ground(path):
    path = Path(path)
    if path.suffix.lower() != ".json":
        return read_ground(path)
    g = _read(path)
    g["audit"] = audit_geometry(g)
    g["source"] = dict(name=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    layers = g["layers"]
    if len({p["id"] for p in layers}) != len(layers):
        raise ValueError("Unique layer numbers required")
    for p in layers:
        if (not all(math.isfinite(p[k]) for k in ["cohesion", "phi", "gamma_t", "gamma_sat"])
                or p["cohesion"] < 0 or not 0 <= p["phi"] < 90 or not 0 < p["gamma_t"] <= p["gamma_sat"]
                or p.get("cohesion_gradient", 0)):
            raise ValueError("Invalid material or unsupported cohesion gradient")
    if (not math.isfinite(g["gamma_water"]) or g["gamma_water"] <= 0 or len(g["water"]) == 1
            or any(b[0] <= a[0] for a, b in zip(g["water"], g["water"][1:]))):
        raise ValueError("Provide positive water weight and a monotone water trace")
    return g


def compare(report, source_sha256, record):
    """Do not promote a tentative or failed BEM state through a surface search."""
    status = record["status"]
    if "levels" in record:
        levels = record["levels"]
        if not levels or any(level.get("source_sha256") != source_sha256 for level in levels):
            raise ValueError("Mismatched or incomplete ground source in mesh study")
        passed = (status == "MESH_SCREEN_PASSED" and len(levels) >= 2
                  and levels[-1].get("comparison", {}).get("passed") is True)
    else:
        if record.get("source_sha256") != source_sha256:
            raise ValueError("BEM source does not match the slope")
        passed = status == "CONVERGED_SRM_ESTIMATE" and record.get("spatial_audit", {}).get("passed") is True
    fs = record.get("safety_factor_estimate") if passed else None
    if fs is not None and (isinstance(fs, bool) or not math.isfinite(fs) or fs <= 0):
        raise ValueError("Invalid reported BEM factor")
    return dict(status=status, reported_bem_estimate=fs, mesh_study="levels" in record,
                differences_lem_minus_bem=({method: best["factor"]-fs
                                          for method, best in report["best_by_method"].items()}
                                         if fs is not None else {}),
                scope="Comparison of reported data only. No global lower bound, proof of failure or independent state replay.")


def run(ground, settings, record=None):
    definition = dict(settings)
    uncertainty = definition.pop("sensitivity", None)
    report = search(ground, **definition)
    report["source_sha256"] = ground["source"]["sha256"]
    report["settings"] = settings
    if uncertainty is not None:
        report["sensitivity"] = sensitivity(ground, definition, **uncertainty)
    if record is not None:
        report["comparison"] = compare(report, report["source_sha256"], record)
    return json_safe(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ground", type=Path, help="EXSSAS input workbook or static slope JSON")
    parser.add_argument("search", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--srm", type=Path, help="Same-source SRM result.json or study.json")
    a = parser.parse_args()
    data = run(load_ground(a.ground), _read(a.search), _read(a.srm) if a.srm else None)
    text = json.dumps(data, allow_nan=False, ensure_ascii=False, indent=2)
    with a.output.open("x", encoding="utf-8") as f:
        f.write(text+"\n")
