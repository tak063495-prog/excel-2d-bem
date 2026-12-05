"""Vary boundary assembly quadrature on unchanged saved Cauchy data."""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from probe_case_corners import Mesh, Material, decode
from elasticbem.operators import Dense


def run(output):
    folder = HERE.parents[1]/"Case3_typed_continuation"
    model = json.loads((folder/"input.json").read_text())
    frame = json.loads((folder/"accepted.json").read_text())["frames"][-1]
    spec = model["regions"][0]
    base = model["integration"]
    original = Mesh(spec["vertices"], spec["elements"], 2, 2, base)
    u,t = decode(original,spec,frame)
    m = spec["material"]
    mat = Material(E=m["E"],nu=m["nu"],dimension=2,state=model["state"],log_reference=original.scale)
    reference = None
    cases = []
    for name, delta in (("original",{}),("regular_only",{"boundary_order":64}),
                        ("near_and_self_only",{"boundary_de_level":4})):
        options = {**base, **delta}
        mesh = Mesh(spec["vertices"],spec["elements"],2,2,options)
        start = time.monotonic()
        op = Dense(mesh, mat)
        terms = (op.apply(np.zeros_like(t),u), op.apply(-t,np.zeros_like(u)))
        action = terms[0]+terms[1]
        if reference is None:
            reference = action
            scale = np.linalg.norm(terms[0])+np.linalg.norm(terms[1])
        cases.append(dict(variant=name, integration=options,
                          normalized_boundary_action_difference=float(np.linalg.norm(action-reference)/scale),
                          maximum_boundary_action_difference_m=float(np.max(abs(action-reference))),
                          seconds=time.monotonic()-start))
        del op
    output.write_text(json.dumps(dict(F=frame["strength_factor"], cases=cases,
        archived_frame=frame["coupled"]["fingerprint"],
        scope="H and G assembly on fixed Cauchy traces; source and strain-map assembly are excluded."),
        indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.output)
