"""Case3 two-factor experiment with fixed BC, material and archived load targets."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

REPO = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(REPO/"source/elastic_bem_unified"))
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.elastoplastic import NonlinearError
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction


def refine_boundary(region):
    points = list(region["vertices"])
    elements, children = [], []
    for a, m, b in region["elements"]:
        x, y, z = np.asarray([points[a], points[m], points[b]])
        if not np.allclose(y, (x+z)/2, rtol=0, atol=1e-12):
            raise ValueError("This control is defined for straight panels")
        start = len(elements)
        if np.linalg.norm(z-x) > .25:
            left = len(points)
            points.extend([((x+y)/2).tolist(), ((y+z)/2).tolist()])
            elements.extend([[a, left, m], [m, left+1, b]])
        else:
            elements.append([a,m,b])
        children.append(list(range(start, len(elements))))
    for bc in region["boundary_conditions"]:
        if np.asarray(bc["values"]).shape != (2,):
            raise ValueError("Refinement requires uniform BC values per panel")
        bc["elements"] = [child for old in bc["elements"] for child in children[old]]
    region["vertices"], region["elements"] = points, elements


def bisect_support(spec):
    polygon = np.asarray(spec["vertices"], dtype=float)
    sides = np.linalg.norm(np.roll(polygon, -1, axis=0)-polygon, axis=1)
    if len(polygon) == 3:
        a,b,c = np.roll(polygon, -int(np.argmax(sides)), axis=0)
        mid = (a+b)/2
        pieces = ([a,mid,c], [mid,b,c])
    elif len(polygon) == 4:
        a,b,c,d = np.roll(polygon, -int(sides[1]+sides[3]>sides[0]+sides[2]), axis=0)
        m,n = (a+b)/2,(c+d)/2
        pieces = ([a,m,n,d], [m,b,c,n])
    else:
        raise ValueError("Only triangular and quadrilateral P0 supports are used")
    return [dict(id=f"{spec['id']}/bisect{i}", vertices=np.asarray(piece).tolist())
            for i,piece in enumerate(pieces)]


def run(args):
    folder = REPO/"validation/elastoplastic/P8/Case3_typed_continuation"
    baseline = json.loads((folder/"input.json").read_text())
    archive = json.loads((folder/"accepted.json").read_text())
    model = deepcopy(baseline)
    region = model["regions"][0]
    if args.variant in ("boundary", "both"):
        refine_boundary(region)
    if args.variant in ("support", "both"):
        region["plastic_support"] = [child for s in region["plastic_support"] for child in bisect_support(s)]
    if args.variant == "corner":
        corner = np.array([16.,4.])
        region["plastic_support"] = [
            child for s in region["plastic_support"]
            for child in (bisect_support(s) if np.linalg.norm(np.asarray(s["vertices"])-corner,axis=1).min()<=1.35 else [s])
        ]
    reference_region = baseline["regions"][0]
    if args.variant in ("support", "control", "corner"):
        assert all(region[k] == reference_region[k] for k in ("vertices","elements","boundary_conditions"))
    if args.variant in ("boundary", "control"):
        assert region["plastic_support"] == reference_region["plastic_support"]
    assert region["material"] == reference_region["material"]

    args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    def write(name, data):
        path = args.output/name
        temp = path.with_suffix(".tmp")
        temp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
        temp.replace(path)

    manifest = json.loads((REPO/"docs/elastoplastic_bem/srm_cases_1_4.json").read_text())
    partition = validate_polygon_partition(manifest["vertices"],[SupportCell(s["vertices"]) for s in region["plastic_support"]])
    write("input.json", model)
    write("partition.json", partition)
    # Use the original fixed-F prefix. Subsequent displacement-controlled
    # points of the archived path constrain a different continuation problem.
    target = archive["frames"][1:10]
    report = dict(variant=args.variant, panels=len(region["elements"]),
                  supports=len(region["plastic_support"]), Fs=None, rows=[],
                  baseline_sha256={n:hashlib.sha256((folder/n).read_bytes()).hexdigest()
                                  for n in ("input.json","accepted.json")})
    def update(status):
        report.update(status=status, seconds=time.monotonic()-start)
        write("report.json", report)
    update("ASSEMBLING")
    with threadpool_limits(1):
        try:
            solver = StrengthReduction(model, archive["frames"][0]["strength_factor"])
            state = solver.initial_state()
            for k,frame in enumerate(target,1):
                F,g = frame["strength_factor"],frame["coupled"]["factors"][-1]
                before = state.fingerprint()
                try:
                    trial = (solver.trial_gravity(g,state) if frame["kind"]=="gravity"
                             else solver.trial_strength(F,state))
                except NonlinearError as error:
                    assert before == state.fingerprint()
                    report["first_rejected"] = dict(step=k,F=F,gravity=g,code=error.code,
                                                   diagnostics=error.report)
                    update("STRICT_TRIAL_REJECTED")
                    break
                state = solver.commit(state,trial)
                report["rows"].append(dict(step=k,F=F,gravity=g,physical=trial.report["physical_checks"]))
                write("accepted.json", state.to_dict())
                update("REPLAYING")
                print(args.variant,k,g,F,flush=True)
            else:
                update("COMPLETED_FIXED_HISTORY")
        except (ValueError, RuntimeError, ArithmeticError) as error:
            report["error"] = f"{type(error).__name__}: {error}"
            update("UNRESOLVED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("variant",choices=("control","boundary","support","both","corner"))
    parser.add_argument("output",type=Path)
    run(parser.parse_args())
