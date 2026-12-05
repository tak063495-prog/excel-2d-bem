"""Compare only common strictly accepted targets with identical holdout coordinates."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from holdout_summary import distribution
from elasticbem.constitutive_mc import MCParameters


def details(run_folder, field_folder):
    run = json.loads((run_folder/"report.json").read_text())
    witness = json.loads((field_folder/"report.json").read_text())
    fields = json.loads((field_folder/"frames.json").read_text())
    recorded = json.loads((field_folder/"provenance.json").read_text())["input_hashes"]
    for name in ("input.json","accepted.json"):
        digest = hashlib.sha256((run_folder/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
        if digest!=recorded[name]:
            raise ValueError("The field audit used a different solver input or checkpoint")
    if not witness["complete_accepted_path_replayed"] or len(fields)!=len(run["rows"]):
        raise ValueError("The accepted prefix needs a complete field replay")
    material = json.loads((run_folder/"input.json").read_text())["regions"][0]["material"]
    measured = []
    for row, field in zip(run["rows"], fields):
        F,g = row["F"],row["gravity"]
        if (F,g)!=(field["strength_factor"],field["gravity_load_factor"]):
            raise ValueError("Field and solver histories differ")
        par = MCParameters(material["E"],material["nu"],material["c"]/F,
                           float(np.rad2deg(np.arctan(np.tan(np.deg2rad(material["phi_deg"]))/F))),
                           material["psi_deg"])
        stresses = np.asarray(field["stress"])
        principal = np.linalg.eigvalsh(stresses)[:,::-1]
        numerator = np.maximum(0.,(principal @ par.yield_normals.T-par.intercept).max(axis=1))
        scale = np.maximum(max(1.,par.c),np.linalg.norm(stresses,axis=(1,2)))
        errors = np.asarray(field["relative_errors"])
        measured.append(dict(step=row["step"],F=F,gravity=g,
                             corner_and_rings=distribution(errors[:23]),
                             domain=distribution(errors[23:]),
                             domain_yield=distribution((numerator/scale)[23:])))
    return run,witness["points"],measured


def main(root,output):
    names = ("control","boundary","support","both")
    labels = names+("corner",) if (root/"corner_holdout"/"report.json").exists() else names
    trials, rows = {}, {}
    points = None
    for label in labels:
        run, xy, values = details(root/label,root/f"{label}_holdout")
        if points is not None and points!=xy:
            raise ValueError("Holdout coordinates changed")
        points = xy
        trials[label] = {k:run[k] for k in ("variant","status","panels","supports","seconds","first_rejected","error") if k in run}
        trials[label]["accepted"] = len(run["rows"])
        trials[label]["maximum_accepted_force_residual"] = max(
            (row["physical"]["relative_force_imbalance"] for row in run["rows"]), default=None)
        rows[label] = values
    comparisons = []
    for entries in zip(*(rows[label] for label in names)):
        if len({(r["step"],r["F"],r["gravity"]) for r in entries}) != 1:
            raise ValueError("Control targets diverged")
        a,b,c,d = [x["domain"]["rms"] for x in entries]
        comparisons.append(dict(step=entries[0]["step"],F=entries[0]["F"],gravity=entries[0]["gravity"],
                                boundary_only_change=b-a,support_only_change=c-a,
                                joint_interaction=d-b-c+a))
    output.write_text(json.dumps(dict(Fs=None, trials=trials, fields=rows,
                                     comparisons=comparisons, points=points,
                                     scope="Contrasts in off-node field RMS at matched load targets, not errors in Fs."),
                                 indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    main(args.root,args.output)
