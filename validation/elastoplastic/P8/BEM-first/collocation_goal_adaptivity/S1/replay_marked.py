"""Equal-budget P0 support marking using design samples separate from holdout."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from threadpoolctl import threadpool_limits

REPO = Path(__file__).resolve().parents[6]
sys.path.insert(0, str(REPO/"source/elastic_bem_unified"))
from elasticbem.adaptive_geometry import validate_polygon_partition
from elasticbem.benchmarks import split_virgin_support
from elasticbem.elastoplastic import NonlinearError
from elasticbem.plastic_support import SupportCell
from elasticbem.strength_reduction import StrengthReduction


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()


def save(path,data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def ranking(design, supports, holdout, mode):
    points = np.asarray(design["points"])
    frozen = np.asarray(holdout)
    owners = np.asarray(design["owner_cells"])
    errors = np.asarray(design["last_frame"]["relative_errors"])
    if (design["sample_set"] != "training" or not design["complete_accepted_path_replayed"]
            or design["last_frame"]["strength_factor"]!=.7
            or design["last_frame"]["gravity_load_factor"]!=1.
            or len(points)!=len(errors) or len(owners)!=len(errors)
            or not np.isfinite(errors).all() or np.any(errors<0)
            or not np.isfinite(points).all() or not np.isfinite(frozen).all()
            or np.any(owners<0) or np.any(owners>=len(supports))
            or not np.all(np.bincount(owners,minlength=len(supports))==4)
            or np.any(np.linalg.norm(points[:,None]-frozen[None],axis=2)<=1e-10)):
        raise ValueError("Expected four disjoint design samples per support at full gravity, F=.7")
    areas = np.asarray([SupportCell(s["vertices"]).measure for s in supports])
    squares = np.bincount(owners,weights=errors**2,minlength=len(supports))/4
    scores = areas*squares if mode=="residual" else areas
    return np.argsort(-scores,kind="stable"),scores


def run(args):
    input_path = args.baseline/"input.json"
    model = load(input_path)
    schedule = load(args.baseline/"accepted.json")["frames"]
    design = load(args.design/"report.json")
    provenance = load(args.design/"provenance.json")
    path = load(args.design/"frames.json")
    targets = [(f["strength_factor"],f["coupled"]["factors"][-1]) for f in schedule[1:6]]
    if (len(path)!=5 or [(f["strength_factor"], f["gravity_load_factor"]) for f in path]!=targets
            or digest(input_path)!=provenance["input_hashes"]["input.json"]):
        raise ValueError("Design evidence uses a different model")
    frozen = load(args.points)["points"]
    destination = deepcopy(model)
    base = model["regions"][0]
    region = destination["regions"][0]
    support = base["plastic_support"]
    order,scores = ranking(design,support,frozen,args.mode)
    count = 8
    selected = set(order[:count])
    region["plastic_support"] = [child for i,s in enumerate(support)
                                 for child in (split_virgin_support(s) if i in selected else [s])]
    assert len(region["plastic_support"])==len(support)+3*count
    assert all(region[k]==base[k] for k in ("vertices","elements","boundary_conditions","material"))
    outline = load(REPO/"docs/elastoplastic_bem/srm_cases_1_4.json")["vertices"]
    refined = [SupportCell(s["vertices"]) for s in region["plastic_support"]]
    centers = np.asarray([cell.center for cell in refined])
    if np.any(np.linalg.norm(centers[:,None]-np.asarray(frozen)[None],axis=2)<=1e-10):
        raise ValueError("A frozen holdout coordinate is a new solve point")
    partition = validate_polygon_partition(outline,refined)
    args.output.mkdir(parents=True,exist_ok=False)
    save(args.output/"input.json",destination)
    report = dict(status="ASSEMBLING", Fs=None, method=args.mode, selected=[int(i) for i in order[:count]],
                  scores=scores.tolist(), partition=partition, supports=len(region["plastic_support"]),
                  baseline_sha256=digest(input_path), design_sha256=digest(args.design/"report.json"),
                  holdout_sha256=digest(args.points), rows=[])
    save(args.output/"report.json",report)
    try:
        solver = StrengthReduction(destination,schedule[0]["strength_factor"])
    except (ValueError, RuntimeError) as error:
        report.update(status="ASSEMBLY_UNRESOLVED",error=str(error),
                      code=getattr(error,"code",type(error).__name__))
        save(args.output/"report.json",report)
        raise
    state = solver.initial_state()
    for i, frame in enumerate(schedule[1:1+args.steps],1):
        F,g = frame["strength_factor"],frame["coupled"]["factors"][-1]
        before = state.fingerprint()
        try:
            trial = (solver.trial_gravity(g,state) if frame["kind"]=="gravity"
                     else solver.trial_strength(F,state))
        except NonlinearError as e:
            assert before==state.fingerprint()
            report.update(status="STRICT_TRIAL_REJECTED",
                          rejection=dict(step=i,F=F,gravity=g,code=e.code,diagnostics=e.report))
            break
        state=solver.commit(state,trial)
        report["rows"].append(dict(F=F,gravity=g,checks=trial.report["physical_checks"]))
        report["status"]="REPLAYING"
        save(args.output/"accepted.json",state.to_dict())
        save(args.output/"report.json",report)
        print(args.mode,i,F,g,flush=True)
    else:
        report["status"]="COMPLETED_FIXED_HISTORY"
    save(args.output/"report.json",report)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("mode",choices=("area","residual"))
    for name in ("baseline","design","points","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--steps",type=int,choices=range(1,10),default=9)
    with threadpool_limits(1):
        run(parser.parse_args())
