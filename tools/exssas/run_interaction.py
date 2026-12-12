"""Run BEM footings, frame coupling or rectangular shell cases from JSON."""
import argparse
import json
from pathlib import Path

from elasticbem.footing import compare_footing, solve_footing
from elasticbem.frame_contact import solve_frame
from elasticbem.plate import solve_shell


def run(data):
    data = dict(data)
    method = data.pop("analysis", "bem_footing")
    methods = dict(bem_footing=solve_footing, compare=compare_footing, frame=solve_frame, shell=solve_shell)
    if method not in methods:
        raise ValueError("Expected bem_footing, compare, frame or shell")
    meta = {key: data.pop(key) for key in ("name", "assumption") if key in data}
    return dict(analysis=method, **meta, result=methods[method](**data))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", help="JSON file or @wall, @pile, @tunnel")
    p.add_argument("output", type=Path)
    args = p.parse_args()
    if args.source.startswith("@"):
        from frame_examples import retaining_wall, laterally_loaded_pile, tunnel_lining
        examples = {"@wall": retaining_wall, "@pile": laterally_loaded_pile, "@tunnel": tunnel_lining}
        if args.source not in examples:
            p.error("Unknown built-in case")
        data = dict(analysis="frame", **examples[args.source]())
    else:
        data = json.loads(Path(args.source).read_text(encoding="utf-8-sig"))
    result = run(data)
    result["inputs"] = data
    text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
    with args.output.open("x", encoding="utf-8") as out:
        out.write(text+"\n")


if __name__ == "__main__":
    main()
