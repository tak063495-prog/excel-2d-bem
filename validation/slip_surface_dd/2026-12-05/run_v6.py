"""Apply the unchanged PR16 evidence gate; compare RPFEM as a separate model."""
import hashlib
import json

import numpy as np

from elasticbem.srm_acceptance import assess_srm, reference_comparison
from run_v1 import HERE, MANIFEST, POLICY, write_json


def upper_jumps(path, sha256):
    """Parse the pinned RP25M001 upper witness and recover internal edge jumps."""
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != sha256 or data[:8] != b"RP25M001":
        raise ValueError("Unexpected RPFEM witness identity.")
    offset = 8

    def take(dtype, count):
        nonlocal offset
        array = np.frombuffer(data, dtype=dtype, count=count, offset=offset)
        offset += array.nbytes
        return array

    nn, ne, nm, nr, _ = take("<i4", 5)
    _, _, fs, _, _ = take("<f8", 5)
    if nr != 0:
        raise ValueError("Expected a soil-only upper witness.")
    xy = take("<f8", nn*2).reshape(nn, 2)
    triangles = take("<i4", ne*5).reshape(ne, 5)[:, :3]
    take("<f8", nm*4+ne*4)
    nb = int(take("<i4", 1)[0])
    offset += 48 * nb
    velocity = take("<f8", int(take("<i4", 1)[0])).reshape(ne, 6, 2)
    if offset != len(data):
        raise ValueError("Unexpected trailing witness bytes.")
    pending, edge_coordinates, weights = {}, [], []
    positions, gauss_weights = np.polynomial.legendre.leggauss(3)
    t = (1 + positions) / 2
    interp = np.c_[(1-t)*(1-2*t), t*(2*t-1), 4*t*(1-t)]
    for element, nodes in enumerate(triangles):
        for edge in range(3):
            next_node = (edge + 1) % 3
            a, b = int(nodes[edge]), int(nodes[next_node])
            loc = [edge, next_node, 3+edge] if a < b else [next_node, edge, 3+edge]
            edge_key = tuple(sorted((a, b)))
            current = velocity[element, loc]
            if edge_key not in pending:
                pending[edge_key] = current
                continue
            previous = pending.pop(edge_key)
            coordinates = xy[list(edge_key)]
            tangent = coordinates[1] - coordinates[0]
            length = np.linalg.norm(tangent)
            jump = interp @ (current - previous)
            weight = length / 2 * (gauss_weights @ abs(jump @ (tangent / length)))
            edge_coordinates.append(coordinates)
            weights.append(weight)
    return fs, np.asarray(edge_coordinates), np.asarray(weights)


def distances(points, line):
    direction = np.diff(line, axis=0)
    offset = points[:, None] - line[:-1]
    fraction = np.einsum("ijk,jk->ij", offset, direction) / np.sum(direction**2, axis=1)
    return np.linalg.norm(offset - np.clip(fraction, 0, 1)[..., None] * direction, axis=2).min(axis=1)


def overlay(case_id, boundary, line, edges, weight):
    x0, y0 = np.min(boundary, axis=0)
    def coords(points):
        return " ".join(f"{40+(x-x0)*34:.2f},{380-(y-y0)*34:.2f}" for x, y in points)
    lines = [f'<polygon points="{coords(boundary)}" fill="#f5f5f5" stroke="#263746"/>']
    for edge, share in zip(edges, weight / weight.max()):
        lines.append(f'<polyline points="{coords(edge)}" stroke="#236aac" stroke-width="{1+3*share:.2f}" opacity="{.3+.65*share:.3f}"/>')
    lines.append(f'<polyline points="{coords(line)}" fill="none" stroke="#bc3a34" stroke-width="2" stroke-dasharray="5 3"/>')
    lines.append('<text x="45" y="410" fill="#236aac">RPFEM: strongest 10% of edge tangential jumps</text>')
    lines.append('<text x="45" y="433" fill="#bc3a34">BEM: minimum elastic stress ratio path</text>')
    name = f"v6-rpfem-{case_id.lower()}.svg"
    (HERE / name).write_text('<svg xmlns="http://www.w3.org/2000/svg" width="760" height="455">\n' + "\n".join(lines) + "\n</svg>\n")
    return name


def run():
    levels = json.loads((HERE / "v1.json").read_text())
    sensitivity = json.loads((HERE / "v1-sensitivity.json").read_text())
    fixed = json.loads((HERE / "v4.json").read_text())["slopes"]
    repeated = json.loads((HERE / "v5.json").read_text())
    ref_directory = HERE / "rpfem-reference"
    rpfem = json.loads((ref_directory / "provenance.json").read_text())
    rows = []
    for index, ref in enumerate(rpfem):
        fine, previous = levels[-1]["cases"][index], levels[-2]["cases"][index]
        case, ratio = fine["id"], fine["ratio"]
        low, high = fine["reference_range"]
        # The PR16 comparator expands from the individual eSPFEM/FEM points.
        # The stated [L,U] has already been expanded, so check membership directly.
        comparison = reference_comparison(ratio, POLICY["cases"][index], POLICY)
        assessment = assess_srm(case, dict(Fs=fixed[index]["Fs"], tolerance_profile="strict",
                                          initial_strength_factor=fixed[index]["continuation_schedule"][0]), POLICY)
        fs, edges, weights = upper_jumps(ref_directory / f"{ref['id']}-witness_upper.bin", ref["witness_sha256"])
        if fs != ref["upper_fs"]:
            raise ValueError("RPFEM status and witness strength differ.")
        line = np.asarray(fine["line_m"])
        distance = distances(edges.mean(axis=1), line)
        positive = weights > 0
        top = positive & (weights >= np.quantile(weights[positive], .9))
        figure = overlay(case, MANIFEST["vertices"], line, edges[top], weights[top])
        row = dict(id=case, **assessment, elastic_candidate=dict(ratio=ratio, allowable_range=[low, high],
                        in_5_percent_band=low <= ratio <= high, **comparison,
                        distance_from_allowable_range=max((low-ratio)/low, (ratio-high)/high, 0),
                        last_primary_level_relative_difference=abs(ratio-previous["ratio"])/ratio,
                        crossed_and_finer_ratios=[x["cases"][index]["ratio"] for x in sensitivity]),
                   fixed_cut=dict(accepted_factors=[f["factor"] for f in fixed[index]["path"] if f["accepted"]],
                                  first_rejected_force=max(x["relative_error"] for x in fixed[index]["path"][-1]["force"])),
                   re_search=repeated[index]["status"],
                   rpfem=dict(**ref, witness_F=fs, ratio_relative_to_stated_upper=ratio/ref["upper_fs"]-1,
                              strongest_edge_weighted_mean_distance_m=np.average(distance[top], weights=weights[top]),
                              strongest_edge_jumps_within_1m_weight_fraction=weights[top & (distance <= 1)].sum()/weights[top].sum(),
                              overlay=figure))
        rows.append(row)
        print(f"{case}: V1 ratio={ratio:.6f}, eSPFEM={comparison['signed_espfem']:+.2%}, "
              f"FEM={comparison['signed_fem']:+.2%}, {assessment['status']}, RPFEM={ref['lower_fs']:.6f}–{ref['upper_fs']:.6f}", flush=True)
    write_json("v6.json", rows)


if __name__ == "__main__":
    run()
