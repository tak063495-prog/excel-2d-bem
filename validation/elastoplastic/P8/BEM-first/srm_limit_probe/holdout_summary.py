"""Separate near-corner queries and domain samples in full-path SRM holdouts."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPO/"source/elastic_bem_unified"))
from elasticbem.constitutive_mc import MCParameters


def distribution(values):
    return dict(count=len(values), maximum=float(np.max(values)),
                rms=float(np.sqrt(np.mean(values**2))), median=float(np.median(values)),
                p90=float(np.quantile(values, .9)),
                fraction_above_1_percent=float(np.mean(values>.01)),
                fraction_above_5_percent=float(np.mean(values>.05)))


def summary(folder, model_path):
    m = json.loads(model_path.read_text())["regions"][0]["material"]
    witness = json.loads((folder/"report.json").read_text())
    frames = json.loads((folder/"frames.json").read_text())
    if not witness["complete_accepted_path_replayed"] or len(frames) != witness["replayed_frames"]:
        raise ValueError("Expected the full independent holdout replay")
    final = frames[-1]
    F = final["strength_factor"]
    par = MCParameters(m["E"], m["nu"], m["c"]/F,
                       float(np.rad2deg(np.arctan(np.tan(np.deg2rad(m["phi_deg"]))/F))), m["psi_deg"])
    stress = np.asarray(final["stress"])
    principal = np.linalg.eigvalsh(stress)[:, ::-1]
    yield_error = np.maximum(0., (principal @ par.yield_normals.T-par.intercept).max(axis=1))
    scale = np.maximum(max(1., par.c), np.linalg.norm(stress, axis=(1, 2)))
    errors = np.asarray(final["relative_errors"])
    points = np.asarray(witness["points"])
    if len(errors) <= 23 or len(points) != len(errors):
        raise ValueError("Expected 3 corner queries, 20 ring queries and a domain sample")
    dep = np.asarray(final["independent_plastic_strain"])-np.asarray(frames[-2]["independent_plastic_strain"])
    activity = np.linalg.norm(dep, axis=(1, 2))
    largest = int(np.argmax(errors))
    provenance = json.loads((folder/"provenance.json").read_text())
    model_digest = hashlib.sha256(model_path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if provenance["input_hashes"]["input.json"] != model_digest:
        raise ValueError("Holdout and material input do not match")
    return dict(F=F, Fs=None, replayed_frames=len(frames), parent_preserved=witness["parent_preserved"],
                input_hashes=provenance["input_hashes"], witness_driver_sha256=provenance["driver_LF_sha256"],
                corner_and_rings=distribution(errors[:23]),
                domain_uniform_samples=distribution(errors[23:]),
                domain_normalized_yield_violation=distribution((yield_error/scale)[23:]),
                corner_normalized_yield_violation=distribution((yield_error/scale)[:23]),
                maximum_error_point=points[largest].tolist(),
                maximum_error_point_last_increment_plastic_norm=float(activity[largest]),
                domain_major_plastic_increment_samples=dict(
                    distribution=distribution(errors[23:][activity[23:]>=np.quantile(activity[23:], .75)]),
                    scope="Upper sampled quartile of independent plastic-strain increment norms"),
                scope="Unweighted fixed Halton observations estimate the spread; finite samples do not establish an area bound or verify a failure mechanism.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(summary(args.folder,args.input), indent=2, allow_nan=False)+"\n")
