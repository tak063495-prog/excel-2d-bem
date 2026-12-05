"""Build a diagnostic replay archive for the separately saved descending candidate."""
import argparse
import json
from pathlib import Path
from shutil import copyfile

from probe_case3_arc import StrengthReduction
from elasticbem.strength_reduction import SRMState, SRMFrame
from elasticbem.elastoplastic import CoupledState, PlasticState


def run(path, out):
    out.mkdir(parents=True, exist_ok=True)
    copyfile(path/"input.json", out/"input.json")
    archive = json.loads((path/"accepted.json").read_text())
    event = json.loads((path/"events.json").read_text())[-1]
    assert event["code"] == "ARC_TURNING_CANDIDATE"
    rows = archive["frames"] + [dict(strength_factor=event["detail"]["F"], kind="strength",
                                    coupled=json.loads((path/"turning_candidate.json").read_text()))]
    frames = []
    for row in rows:
        raw = row["coupled"]
        state = CoupledState(raw["signature"], raw["boundary_unknown"],
                             tuple(PlasticState.from_dict(x) for x in raw["plastic_states"]), tuple(raw["factors"]))
        assert state.fingerprint() == raw["fingerprint"]
        frames.append(SRMFrame(row["strength_factor"], row["kind"], state))
    assert SRMState(archive["signature"],tuple(frames[:-1])).fingerprint() == archive["fingerprint"]
    (out/"accepted.json").write_text(json.dumps(SRMState(archive["signature"],tuple(frames)).to_dict()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.path, args.out)
