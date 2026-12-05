"""Retry a rejected fixed-F Case3 step with PR15's six-face complementarity."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE))

from complementarity_strength_trial import trial
from elasticbem.elastoplastic import NonlinearError
from elasticbem.strength_reduction import StrengthReduction


def run(path, out, factor):
    files = {n: (path/n).read_bytes() for n in ("input.json", "accepted.json")}
    model, archive = (json.loads(raw) for raw in files.values())
    out.mkdir(parents=True, exist_ok=False)
    report = dict(Fs=None, F=factor, status="RESTORING",
                  input_hashes={n: hashlib.sha256(raw).hexdigest() for n, raw in files.items()})

    def save():
        (out/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

    save()
    solver = StrengthReduction(model, archive["frames"][0]["strength_factor"])
    parent = solver.restore(archive)
    before = parent.fingerprint()
    report.update(parent_F=parent.current.strength_factor, status="TRIAL")
    save()
    try:
        attempt = trial(solver, parent, factor)
        candidate = solver.commit(parent, attempt)
    except NonlinearError as error:
        report.update(status=error.code, detail=error.report)
    else:
        report.update(status="ACCEPTED_EQUILIBRIUM_ONLY", detail=attempt.report)
        (out/"accepted.json").write_text(json.dumps(candidate.to_dict(), allow_nan=False)+"\n")
    assert parent.fingerprint() == before
    report["parent_preserved"] = True
    save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("parent", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--F", type=float, default=.8)
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.parent, args.out, args.F)
