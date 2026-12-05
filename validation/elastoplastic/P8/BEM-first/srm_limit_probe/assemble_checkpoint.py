"""Append one or both published Case3 frames to the unchanged archived checkpoint."""
import argparse
import json
from pathlib import Path


def append_frame(parent, directory, identifier):
    extension = json.loads((directory/f"case3_{identifier}_frame.json").read_text())
    frame = extension["frame"]
    if (parent["fingerprint"] != extension["parent_fingerprint"] or
            parent["signature"] != extension["signature"] or
            frame["coupled"]["factors"][:-1] != parent["frames"][-1]["coupled"]["factors"] or
            frame["strength_factor"] <= parent["frames"][-1]["strength_factor"]):
        raise ValueError("Select the original Case3 typed-continuation checkpoint")
    frame["coupled"]["boundary_unknown"] = json.loads(
        (directory/f"case3_{identifier}_boundary.json").read_text())
    parent["frames"].append(frame)
    parent["fingerprint"] = extension["fingerprint"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("parent", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--latest", action="store_true", help="Append both published frames")
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    parent = json.loads(args.parent.read_text())
    append_frame(parent, directory, "1218428")
    if args.latest:
        append_frame(parent, directory, "1218936")
    with args.output.open("x") as output:
        json.dump(parent, output, allow_nan=False)
        output.write("\n")
