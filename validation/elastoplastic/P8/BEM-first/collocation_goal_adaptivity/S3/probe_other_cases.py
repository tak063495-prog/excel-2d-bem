"""Explore a bounded arc from an accepted slope checkpoint and retry descending steps."""
import argparse
import json
from pathlib import Path

from probe_case3_arc import StrengthReduction, NonlinearError, arc_trial, threadpool_limits


def run(source, output):
    archive = json.loads((source/"accepted.json").read_text())
    solver = StrengthReduction(json.loads((source/"input.json").read_text()), archive["frames"][0]["strength_factor"])
    parent = solver.restore(archive)
    report = dict(start=parent.current.strength_factor, fingerprint=parent.fingerprint(), trials=[], candidate=None)
    step = .04
    confirmations = []
    for _ in range(36):
        row = dict(parent=parent.current.strength_factor, step=step)
        try:
            trial = arc_trial(solver, parent, step)
        except NonlinearError as exc:
            row.update(code=exc.code, F=exc.report.get("F"), force=exc.report.get("relative_force_imbalance",
                       exc.report.get("physical_checks", {}).get("relative_force_imbalance")))
            if exc.code == "ARC_TURNING_CANDIDATE":
                confirmations.append(step)
            step /= 2
        else:
            row.update(code="ACCEPTED", F=trial.report["F"])
            if confirmations:
                confirmations.clear()
            parent = solver.commit(parent, trial)
            step = min(.08, step*1.5)
        report["trials"].append(row)
        report["last_accepted"] = parent.current.strength_factor
        if len(confirmations) >= 3:
            report["candidate"] = parent.current.strength_factor
        output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        print(row,flush=True)
        if report["candidate"] is not None or step < .0001:
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.source,args.output)
