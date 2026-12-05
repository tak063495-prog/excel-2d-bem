"""Compare matched archived-load targets with identical frozen off-node samples."""
import argparse
import json
from pathlib import Path

import numpy as np

from replay_marked import digest, load


CORNER_POINTS = 23
HOLDOUT_POINTS = 50


def compare(variants):
    rows, status, points = {}, {}, None
    for name, run_dir, audit_dir in variants:
        solve = load(run_dir/"report.json")
        audit = load(audit_dir/"report.json")
        provenance = load(audit_dir/"provenance.json")
        if not audit["complete_accepted_path_replayed"] or len(audit["points"]) != HOLDOUT_POINTS:
            raise ValueError("Expected the full accepted path at 50 frozen points")
        if set(provenance["input_hashes"]) != {"input.json", "accepted.json"}:
            raise ValueError("Expected model and accepted-history checksums")
        for filename, checksum in provenance["input_hashes"].items():
            if digest(run_dir/filename)!=checksum:
                raise ValueError("Audit used a different model/history pair")
        if points is not None and points!=audit["points"]:
            raise ValueError("Holdout coordinates changed")
        points = audit["points"]
        status[name] = dict(status=solve["status"], accepted=len(solve.get("rows",[])),
                            rejection=solve.get("rejection",solve.get("first_rejected")),
                            state_points=len(load(run_dir/"input.json")["regions"][0]["plastic_support"]))
        if "selected" in solve:
            status[name]["selected"]=solve["selected"]
        rows[name]=[]
        frames = load(audit_dir/"frames.json")
        if len(frames) != status[name]["accepted"]:
            raise ValueError("Audit and solve accepted frame counts differ")
        for frame in frames:
            error=np.asarray(frame["relative_errors"])
            if error.shape != (HOLDOUT_POINTS,) or not np.isfinite(error).all():
                raise ValueError("Expected finite errors at all holdout points")
            domain = error[CORNER_POINTS:]
            rows[name].append(dict(F=frame["strength_factor"],gravity=frame["gravity_load_factor"],
                                   domain_rms=float(np.linalg.norm(domain)/np.sqrt(len(domain))),
                                   maximum=float(max(error)),domain_above_one_percent=int(np.count_nonzero(domain>.01))))
    common=[]
    for values in zip(*rows.values()):
        if len({(r["F"],r["gravity"]) for r in values})!=1:
            raise ValueError("Accepted load paths differ")
        common.append(dict(F=values[0]["F"],gravity=values[0]["gravity"],
                           RMS={name:v["domain_rms"] for name,v in zip(rows,values)}))
    return dict(Fs=None,variants=status,paths=rows,common=common,
                scope="Off-node composite diagnostics only; neither fixed F nor RMS estimates Fs.")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--variant",nargs=3,metavar=("NAME","RUN","HOLDOUT"),action="append",required=True)
    args=parser.parse_args()
    config=[(label,Path(run),Path(audit)) for label,run,audit in args.variant]
    args.output.write_text(json.dumps(compare(config),indent=2,allow_nan=False)+"\n")
