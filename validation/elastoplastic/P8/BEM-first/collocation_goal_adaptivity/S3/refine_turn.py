"""Resolve the sign of the next dF from the same accepted peak-side state."""
import argparse
import json
from pathlib import Path
from shutil import copyfile

from probe_case3_arc import StrengthReduction, NonlinearError, arc_trial, threadpool_limits
from elasticbem.strength_reduction import SRMState, SRMFrame
from elasticbem.elastoplastic import CoupledState, PlasticState


def run(path, out):
    out.mkdir(parents=True, exist_ok=False)
    copyfile(path/"input.json", out/"input.json")
    archive = json.loads((path/"accepted.json").read_text())
    solver = StrengthReduction(json.loads((path/"input.json").read_text()), archive["frames"][0]["strength_factor"])
    parent = solver.restore(archive)
    results = []
    for step in (.02, .01, .005):
        try:
            attempt = arc_trial(solver, parent, step)
        except NonlinearError as error:
            detail = dict(error.report)
            raw = detail.pop("candidate", None)
            if raw and not (out/"accepted.json").exists():
                state = CoupledState(raw["signature"], raw["boundary_unknown"],
                                     tuple(PlasticState.from_dict(x) for x in raw["plastic_states"]), tuple(raw["factors"]))
                branch = SRMState(parent.signature, parent.frames+(SRMFrame(detail["F"],"strength",state),))
                # Diagnostic replay only. The production monotone archive stays separate.
                (out/"accepted.json").write_text(json.dumps(branch.to_dict()))
            code = error.code
        else:
            detail = attempt.report
            code = "ACCEPTED"
        results.append(dict(step=step,code=code,F=detail.get("F"),physical=detail.get("physical_checks")))
        (out/"refinement.json").write_text(json.dumps(results,indent=2))
        print(step, code, detail.get("F"),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.path, args.out)
