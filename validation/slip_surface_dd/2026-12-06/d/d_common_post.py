"""post-processing helpers: F at mechanism formation (first step with all nodes sliding or open) from a d2 JSON."""
import json

import numpy as np


def mech(d):
    st = d["steps"]
    k = next((i for i, r in enumerate(st) if r["sliding_nodes"] + r["open_nodes"] == r["nodes"]), None)
    if k is None:
        return None
    post = [r for r in st[k:] if r["sliding_nodes"] + r["open_nodes"] == r["nodes"]]
    mm = np.array([r["mean_slip_m"] for r in post])
    ff = np.array([r["F"] for r in post])
    slope = float(np.polyfit(mm, ff, 1)[0]) if len(post) >= 3 and np.ptp(mm) > 0 else None
    return dict(step=k, F_mech=st[k]["F"], m_mech_mm=st[k]["mean_slip_m"] * 1e3, force_rel_mech=st[k]["max_force_rel"],
                F_max=max(r["F"] for r in st), dF_dm_per_m=slope, nodes=st[k]["nodes"],
                min_force_rel_after_mech=min(r["max_force_rel"] for r in post))
