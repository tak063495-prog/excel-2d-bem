"""Item 2 follow-up: why the Case3 elastic-stress search sticks to the lowest allowed level.

Decomposes the stress ratio R = int(c + tan(phi) sigma_n) ds / int(tau) ds of Case3 cuts from
b2-case3-ranges.json (floor 0 m and floor 3 m variants) into zones: crest (x < 10, level ground),
slope (10 <= x <= 16), toe (x > 16). Midpoint rule on sub-segments <= 0.1 m (diagnostic only, the
ratios of record are those in b2-case3-ranges.json). For comparison the same integrals are evaluated
with a level-ground geostatic field sigma_v = gamma*d, sigma_h = K0*sigma_v, K0 = nu/(1-nu), d = depth
below the local ground line, to show how much driving shear the elastic (K0 != 1) state provides
in level ground, where no failure mechanism exists. Output b2b-case3-decomp.json.
"""
import json
import math

import numpy as np
from threadpoolctl import threadpool_limits

from common_b import HERE, FieldCache, write_json
from run_b1_search import solve
from run_v1 import CONFIG, MANIFEST, slope_model


def segments(line, step=.1):
    mids, tang, lens = [], [], []
    for a, b in zip(line[:-1], line[1:]):
        k = max(1, int(np.ceil(np.linalg.norm(b - a) / step)))
        for j in range(k):
            p, q = a + (b - a) * j / k, a + (b - a) * (j + 1) / k
            mids.append((p + q) / 2)
            lens.append(np.linalg.norm(q - p))
            tang.append((q - p) / np.linalg.norm(q - p))
    return np.array(mids), np.array(tang), np.array(lens)


def integrals(stress, tang, lens, c, tanphi):
    normal = np.c_[-tang[:, 1], tang[:, 0]]
    trac = np.einsum("nij,nj->ni", stress, normal)
    sn = -np.sum(trac * normal, axis=1)  # compression positive
    tau = np.sum(trac * tang, axis=1)
    return dict(length=float(lens.sum()), resist=float(np.sum((c + tanphi * np.maximum(sn, 0)) * lens)),
                drive=float(np.sum(tau * lens)))


def main():
    cache = FieldCache(*solve(slope_model(.5)))
    mat = MANIFEST["material"]
    k0 = mat["nu"] / (1 - mat["nu"])
    ground = np.asarray(CONFIG["slope_ground_m"])
    b2 = json.loads((HERE / "b2-case3-ranges.json").read_text())
    case = MANIFEST["cases"][2]
    c, tanphi = case["c"], math.tan(math.radians(case["phi_deg"]))
    out = dict(K0=k0, gamma=mat["gamma"], rows=[])
    for label in ("wide ranges", "wide ranges, floor 3 m"):
        row = next(r for r in b2["rows"] if r["id"] == "Case3" and r["variant"]["label"] == label)
        line = np.asarray(row["line_m"])
        mids, tang, lens = segments(line)
        s = cache(mids)[:, :2, :2]
        depth = np.interp(mids[:, 0], *ground.T) - mids[:, 1]
        geo = np.zeros_like(s)
        geo[:, 0, 0], geo[:, 1, 1] = -k0 * mat["gamma"] * depth, -mat["gamma"] * depth
        zones = dict(crest=mids[:, 0] < 10, slope=(mids[:, 0] >= 10) & (mids[:, 0] <= 16), toe=mids[:, 0] > 16)
        rec = dict(variant=label, b2_ratio=row["ratio"], min_y_m=row["min_y_m"], zones={})
        for name, sel in dict(all=np.ones(len(mids), bool), **zones).items():
            if not sel.any():
                continue
            e = integrals(s[sel], tang[sel], lens[sel], c, tanphi)
            g = integrals(geo[sel], tang[sel], lens[sel], c, tanphi)
            rec["zones"][name] = dict(elastic=e, geostatic_K0=g)
        tot = rec["zones"]["all"]["elastic"]
        rec["midpoint_ratio"] = tot["resist"] / tot["drive"]
        rec["crest_share_of_drive"] = rec["zones"]["crest"]["elastic"]["drive"] / tot["drive"]
        rec["crest_geostatic_share_of_crest_drive"] = (rec["zones"]["crest"]["geostatic_K0"]["drive"]
                                                       / rec["zones"]["crest"]["elastic"]["drive"])
        out["rows"].append(rec)
        print(json.dumps(dict(variant=label, b2_ratio=round(row["ratio"], 5), midpoint_ratio=round(rec["midpoint_ratio"], 5),
                              crest_share=round(rec["crest_share_of_drive"], 3),
                              crest_geo_share=round(rec["crest_geostatic_share_of_crest_drive"], 3),
                              zones={k: {kk: round(vv, 2) for kk, vv in v["elastic"].items()} for k, v in rec["zones"].items()})),
              flush=True)
    write_json("b2b-case3-decomp.json", out)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
