"""Continue the accepted Case3 path with adaptive arc steps and a fixed parent per trial."""
import argparse
import json
from pathlib import Path
from shutil import copyfile

from probe_case3_arc import StrengthReduction, NonlinearError, arc_trial, threadpool_limits


def run(source, output, target):
    output.mkdir(parents=True, exist_ok=False)
    copyfile(source/"input.json", output/"input.json")
    model = json.loads((source/"input.json").read_text())
    archive = json.loads((source/"accepted.json").read_text())
    solver = StrengthReduction(model, archive["frames"][0]["strength_factor"])
    parent = solver.restore(archive)
    step = .04
    events = []
    while parent.current.strength_factor < target:
        try:
            trial = arc_trial(solver, parent, step)
        except NonlinearError as exc:
            detail = dict(exc.report)
            candidate = detail.pop("candidate", None)
            if candidate:
                (output/"turning_candidate.json").write_text(json.dumps(candidate))
            events.append(dict(parent_F=parent.current.strength_factor, step=step, code=exc.code, detail=detail))
            step /= 2
        else:
            parent = solver.commit(parent, trial)
            events.append(dict(F=parent.current.strength_factor, step=step, code="ACCEPTED", detail=trial.report))
            (output/"accepted.json").write_text(json.dumps(parent.to_dict()))
            step = min(.04, step*1.5)
        (output/"events.json").write_text(json.dumps(events, indent=2, allow_nan=False))
        print(events[-1]["code"], parent.current.strength_factor,step,flush=True)
        if step < .0002 or events[-1]["code"] == "ARC_TURNING_CANDIDATE":
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--target", type=float, default=1.216067)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.source, args.output, args.target)
